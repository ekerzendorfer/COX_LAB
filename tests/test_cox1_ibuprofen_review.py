"""Independent checks of the frozen COX-1 review's source and scientific claims."""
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
from review_pilot_20261202 import one_sdf, stereo_from_xyz, chiral_records
from review_cox1_ibuprofen_20261203 import sequence_correspondence

REVIEW = ROOT / "docs/matrix-runs/20261203T105057Z-73451450"


class Cox1IbuprofenReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads((REVIEW / "scientific-review.json").read_text())
        cls.provenance = json.loads((REVIEW / "review-provenance.json").read_text())
        cls.ref_text = gzip.decompress((REVIEW / "source/1EQG.cif.gz").read_bytes()).decode()
        cls.pred_text = (REVIEW / "source/input_model_0.cif").read_text()

    def test_retained_originals_match_archive_manifest_and_reference_digest(self):
        manifest = json.loads((REVIEW / "source/run-manifest.json").read_text())
        manifest_files = {f["path"]: f for f in manifest["files"]}
        for item in self.provenance["original_files"]:
            data = (ROOT / item["repository_path"]).read_bytes()
            self.assertEqual(len(data), item["bytes"])
            self.assertEqual(hashlib.sha256(data).hexdigest(), item["sha256"])
            if item["original_return_path"] in manifest_files:
                self.assertEqual(item["sha256"], manifest_files[item["original_return_path"]]["sha256"])
        self.assertEqual(hashlib.sha256(self.ref_text.encode()).hexdigest(),
                         self.report["sources"]["reference_mmcif_uncompressed_sha256"])

    def test_species_correspondence_cannot_be_mistaken_for_identical_sequence(self):
        source = "".join((ROOT / "data/matrix/v0.5a/proteins/cox1.fasta").read_text().splitlines()[1:])
        ref = MMCIF2Dict(io.StringIO(self.ref_text))["_entity_poly.pdbx_seq_one_letter_code_can"][0].replace("\n", "")
        pairs, mapping = sequence_correspondence(source, ref)
        self.assertEqual(len(pairs), 548)
        self.assertEqual(mapping["identical_residues"], 490)
        self.assertFalse(self.report["correspondence_policy"]["same_species"])
        variant = next(x for x in mapping["substitutions"] if x["reference_auth_seq_id"] == 513)
        self.assertEqual((variant["mouse_residue"], variant["ovine_residue"]), ("Q", "H"))
        self.assertEqual(variant["mouse_P22437_position"], 515)

    def test_biopython_independent_superimposer_confirms_whole_protein_fit(self):
        parser = MMCIFParser(QUIET=True)
        prediction = parser.get_structure("prediction", io.StringIO(self.pred_text))[0]["A"]
        reference = parser.get_structure("reference", io.StringIO(self.ref_text))[0]
        for chain, result in self.report["reference_comparisons"].items():
            fixed = [reference[chain][p + 34]["CA"] for p in range(1, 549)]
            moving = [prediction[p]["CA"] for p in range(1, 549)]
            fitter = Superimposer()
            fitter.set_atoms(fixed, moving)
            fit = result["protein_alignment"]
            # Bio.PDB stores atom coordinates as float32, so use a tolerance
            # reflecting that parser representation rather than hiding drift.
            self.assertAlmostEqual(fitter.rms, fit["rmsd_angstrom"], places=5)
            np.testing.assert_allclose(fitter.rotran[0], fit["rotation"], atol=2e-6)
            np.testing.assert_allclose(fitter.rotran[1], fit["translation_angstrom"], atol=2e-5)
            self.assertAlmostEqual(np.linalg.det(fitter.rotran[0]), 1.0, places=10)
            self.assertEqual(fit["atom_count"], 548)
            self.assertFalse(fit["ligand_refit"])

    def test_rdkit_calcrms_confirms_pose_without_ligand_refitting(self):
        # Independently sum distances through RDKit's fixed-frame CalcRMS;
        # unlike AlignMol/GetBestRMS it must not move or align the ligand.
        for result in self.report["reference_comparisons"].values():
            rows = result["ligand_pose"]["atom_mapping"]
            first, second = Chem.RWMol(), Chem.RWMol()
            for row in rows:
                elem = "O" if row["reference_atom_name"].startswith("O") else "C"
                first.AddAtom(Chem.Atom(elem)); second.AddAtom(Chem.Atom(elem))
            predicted, reference = first.GetMol(), second.GetMol()
            for mol, key in [(predicted, "prediction_aligned_xyz_angstrom"),
                             (reference, "reference_xyz_angstrom")]:
                conf = Chem.Conformer(len(rows))
                for i, row in enumerate(rows):
                    conf.SetAtomPosition(i, row[key])
                mol.AddConformer(conf)
            before = np.array(predicted.GetConformer().GetPositions())
            rmsd = rdMolAlign.CalcRMS(predicted, reference, map=[[(i, i) for i in range(len(rows))]])
            self.assertAlmostEqual(rmsd, result["ligand_pose"]["rmsd_angstrom"], places=12)
            np.testing.assert_array_equal(before, predicted.GetConformer().GetPositions())

    def test_original_ligand_coordinates_encode_s_and_are_not_repaired(self):
        cif = MMCIF2Dict(io.StringIO(self.pred_text))
        rows = {cif["_atom_site.label_atom_id"][i]: [float(cif[f"_atom_site.Cartn_{axis}"][i]) for axis in "xyz"]
                for i, chain in enumerate(cif["_atom_site.label_asym_id"]) if chain == "L"}
        pose = json.loads((REVIEW / "pose-check-rechecked.json").read_text())
        names = pose["mapping"]["atom_names_in_graph_order"]
        coordinates = np.array([rows[n] for n in names])
        graph = one_sdf(REVIEW / "source/parsed-LIG1.sdf")
        observed = stereo_from_xyz(graph, coordinates)
        self.assertEqual([x["cip"] for x in chiral_records(observed, names)], ["S"])
        np.testing.assert_array_equal(coordinates, observed.GetConformer().GetPositions())
        self.assertFalse(self.report["safe_loading"]["coordinate_mutation"])
        self.assertEqual(self.report["safe_loading"]["pickle_files_loaded"], [])


if __name__ == "__main__":
    unittest.main()
