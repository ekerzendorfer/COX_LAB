"""Independent checks of the COX-1/CEL case and its limited reference quality."""
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from rdkit.Chem import rdMolAlign

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from review_pilot_20261202 import one_sdf, stereo_from_xyz, mappings_with_resonance
from review_cox1_celecoxib_20261203 import (
    ccd_heavy_graph, reference_data, reference_validation, sequence_correspondence,
)

REVIEW = ROOT / "docs/matrix-runs/20261203T154242Z-18c5c05e"


class Cox1CelecoxibReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads((REVIEW / "scientific-review.json").read_text())
        cls.provenance = json.loads((REVIEW / "review-provenance.json").read_text())
        cls.ref_text = gzip.decompress((REVIEW / "source/3KK6.cif.gz").read_bytes()).decode()
        cls.pred_text = (REVIEW / "source/input_model_0.cif").read_text()
        cls.pred_cif = MMCIF2Dict(io.StringIO(cls.pred_text))
        cls.ref_cif = MMCIF2Dict(io.StringIO(cls.ref_text))

    def test_retained_sources_match_original_manifest_and_reference_digests(self):
        manifest = json.loads((REVIEW / "source/run-manifest.json").read_text())
        originals = {item["path"]: item for item in manifest["files"]}
        for item in self.provenance["original_files"]:
            data = (ROOT / item["repository_path"]).read_bytes()
            self.assertEqual(len(data), item["bytes"])
            self.assertEqual(hashlib.sha256(data).hexdigest(), item["sha256"])
            if item["original_return_path"] in originals:
                self.assertEqual(item["sha256"], originals[item["original_return_path"]]["sha256"])
        self.assertEqual(hashlib.sha256(self.ref_text.encode()).hexdigest(),
                         self.report["sources"]["reference_mmcif_uncompressed_sha256"])
        self.assertEqual(self.report["original_archive_validation"]["files_verified_byte_equal"], 56)

    def test_homolog_mapping_preserves_species_and_current_sequence_differences(self):
        source = "".join((ROOT / "data/matrix/v0.5a/proteins/cox1.fasta").read_text().splitlines()[1:])
        ref = MMCIF2Dict(io.StringIO(self.ref_text))["_entity_poly.pdbx_seq_one_letter_code_can"][0].replace("\n", "")
        pairs, mapping = sequence_correspondence(source, ref)
        self.assertEqual(pairs, [(p, p + 3) for p in range(1, 549)])
        self.assertEqual(mapping["identical_residues"], 490)
        variant = next(x for x in mapping["substitutions"] if x["reference_auth_seq_id"] == 513)
        self.assertEqual((variant["mouse_residue"], variant["ovine_residue"], variant["mouse_P22437_position"]), ("Q", "H", 515))
        ovine = "".join((REVIEW / "source/P05979.fasta").read_text().splitlines()[1:])
        self.assertEqual([(i + 32, a, b) for i, (a, b) in enumerate(zip(ref, ovine[31:584])) if a != b],
                         [(164, "G", "D"), (193, "G", "S")])
        self.assertFalse(self.report["correspondence_policy"]["same_species"])

    def test_reference_alternates_and_zero_occupancies_are_explicit(self):
        data, atoms = reference_data(REVIEW / "source/3KK6.cif.gz")
        self.assertTrue(all(a["type_symbol"] not in {"H", "D"} and float(a["occupancy"]) > 0 for a in atoms))
        for chain in "AB":
            ca = [a for a in atoms if a["label_asym_id"] == chain and a["label_atom_id"] == "CA"]
            self.assertEqual(len(ca), 553)
            self.assertEqual(len({a["label_seq_id"] for a in ca}), 553)
        choices = {(a["label_chain"], a["auth_seq_id"]): a["chosen_alt_id"] for a in data["_review.altloc_selection"]}
        self.assertEqual(choices[("A", "543")], "A")
        self.assertEqual(choices[("B", "120")], "A")
        self.assertEqual(choices[("B", "520")], "A")
        self.assertEqual({float(a["occupancy"]) for a in atoms if a["label_comp_id"] == "CEL" and a["auth_asym_id"] == "B"}, {0.5})

    def test_biopython_independent_superimposer_confirms_whole_protein_fit(self):
        parser = MMCIFParser(QUIET=True)
        prediction = parser.get_structure("prediction", io.StringIO(self.pred_text))[0]["A"]
        reference = parser.get_structure("reference", io.StringIO(self.ref_text))[0]
        for chain, result in self.report["reference_comparisons"].items():
            # Bio.PDB independently selects highest-occupancy conformers;
            # equal occupancies choose the first deposited A conformer.
            fixed = [reference[chain][p + 34]["CA"] for p in range(1, 549)]
            moving = [prediction[p]["CA"] for p in range(1, 549)]
            fitter = Superimposer()
            fitter.set_atoms(fixed, moving)
            fit = result["protein_alignment"]
            self.assertAlmostEqual(fitter.rms, fit["rmsd_angstrom"], places=5)
            np.testing.assert_allclose(fitter.rotran[0], fit["rotation"], atol=2e-6)
            np.testing.assert_allclose(fitter.rotran[1], fit["translation_angstrom"], atol=2e-5)
            self.assertAlmostEqual(np.linalg.det(fitter.rotran[0]), 1.0, places=10)
            self.assertEqual(fit["atom_count"], 548)
            self.assertFalse(fit["ligand_refit"])

    def test_neutral_achiral_identity_and_rdkit_pose_without_ligand_fit(self):
        coordinates = {self.pred_cif["_atom_site.label_atom_id"][i]:
                       [float(self.pred_cif[f"_atom_site.Cartn_{axis}"][i]) for axis in "xyz"]
                       for i, chain in enumerate(self.pred_cif["_atom_site.label_asym_id"]) if chain == "L"}
        pose = json.loads((REVIEW / "pose-check-rechecked.json").read_text())
        names = pose["mapping"]["atom_names_in_graph_order"]
        original = np.array([coordinates[n] for n in names])
        graph = stereo_from_xyz(one_sdf(REVIEW / "source/parsed-LIG1.sdf"), original)
        ccd, reference_names = ccd_heavy_graph(ROOT / "data/matrix/v0.5a/source/CEL.cif")
        mappings, _ = mappings_with_resonance(ccd, graph, True)
        self.assertEqual((graph.GetNumAtoms(), graph.GetNumBonds(), Chem.GetFormalCharge(graph)), (26, 28, 0))
        self.assertEqual(Chem.FindMolChiralCenters(graph, includeUnassigned=True), [])
        self.assertEqual(len(mappings), 48)
        np.testing.assert_array_equal(original, graph.GetConformer().GetPositions())
        for result in self.report["reference_comparisons"].values():
            fit, rows = result["protein_alignment"], result["ligand_pose"]["atom_mapping"]
            by_ref = {row["reference_atom_name"]: row for row in rows}
            for row in rows:
                index = self.ref_cif["_atom_site.id"].index(row["reference_atom_site_id"])
                self.assertEqual(self.ref_cif["_atom_site.label_atom_id"][index], row["reference_atom_name"])
                self.assertEqual(self.ref_cif["_atom_site.auth_asym_id"][index], result["reference_protein_label_chain"])
                self.assertEqual([float(self.ref_cif[f"_atom_site.Cartn_{axis}"][index]) for axis in "xyz"],
                                 row["reference_xyz_angstrom"])
            chosen = tuple(names.index(by_ref[n]["prediction_atom_name"]) for n in reference_names)
            self.assertIn(chosen, mappings)
            moved = original @ np.array(fit["rotation"]) + np.array(fit["translation_angstrom"])
            prediction = stereo_from_xyz(graph, moved)
            reference = stereo_from_xyz(ccd, np.array([by_ref[n]["reference_xyz_angstrom"] for n in reference_names]))
            before = np.array(prediction.GetConformer().GetPositions())
            rmsd = rdMolAlign.CalcRMS(prediction, reference, map=[[(j, i) for i, j in enumerate(chosen)]])
            self.assertAlmostEqual(rmsd, result["ligand_pose"]["rmsd_angstrom"], places=12)
            np.testing.assert_array_equal(before, prediction.GetConformer().GetPositions())

    def test_reference_quality_cautions_survive_a_good_global_pose(self):
        validation = reference_validation(REVIEW / "source/3KK6-validation.xml.gz")
        self.assertTrue(validation["ligands"]["A"]["ligand_clashes_outlier_flag"])
        self.assertEqual(validation["ligands"]["A"]["bond_length_outlier_count"], 11)
        self.assertGreater(self.report["reference_comparisons"]["A"]["heme"]["Fe_His_NE2_angstrom"]["reference"], 3.8)
        self.assertEqual(self.report["predicted_ligand_contacts"]["unexcluded_heavy_pairs_below_2_angstrom"], 0)
        self.assertAlmostEqual(self.report["predicted_ligand_contacts"]["minimum_distance_angstrom"], 2.475504479111278)
        self.assertGreaterEqual(len(self.report["specific_local_cautions"]), 4)
        self.assertFalse(self.report["safe_loading"]["coordinate_mutation"])
        self.assertEqual(self.report["safe_loading"]["pickle_files_loaded"], [])


if __name__ == "__main__":
    unittest.main()
