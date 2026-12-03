"""Independent scientific invariants for the fixed four-case teaching package."""
from __future__ import annotations

from collections import defaultdict
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from Bio.SVDSuperimposer import SVDSuperimposer
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_matrix_comparison_data as builder


def atoms_from_package(dataset):
    structure = dataset["structure"]
    return [{**structure["atom_defaults"], **dict(zip(structure["atom_columns"], row, strict=True)),
             "id": structure["atom_id_prefix"] + row[0]} for row in structure["atom_rows"]]


def original_cif(path):
    payload = path.read_bytes()
    if path.suffix == ".gz":
        payload = gzip.decompress(payload)
    data = MMCIF2Dict(io.StringIO(payload.decode("utf-8")))
    keys = [k for k in data if k.startswith("_atom_site.")]
    return data, [{k.split(".", 1)[1]: data[k][i] for k in keys} for i in range(len(data[keys[0]]))]


def point(atom):
    return np.array([float(atom["Cartn_" + axis]) for axis in "xyz"])


def fasta(path):
    return "".join(line.strip() for line in path.read_text().splitlines() if not line.startswith(">"))


class MatrixComparisonDataTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = ROOT / "data/matrix-comparison/v0.5b/matrix.json"
        cls.package = json.loads(cls.path.read_text())
        cls.datasets = {d["id"]: d for d in cls.package["datasets"]}
        cls.atoms = {key: atoms_from_package(d) for key, d in cls.datasets.items()}
        cls.cifs = {key: original_cif(ROOT / d["source"]["mmcif"]["path"]) for key, d in cls.datasets.items()}

    def test_hash_manifest_and_offline_byte_reproduction(self):
        manifest = json.loads((self.path.parent / "manifest.json").read_text())
        self.assertEqual(hashlib.sha256(self.path.read_bytes()).hexdigest(), manifest["matrix"]["sha256"])
        self.assertEqual(self.path.stat().st_size, manifest["matrix"]["bytes"])
        self.assertEqual(manifest["case_count"], 4)
        self.assertEqual(manifest["dataset_count"], 8)
        for source in [*manifest["sources"], manifest["builder"]]:
            self.assertEqual(hashlib.sha256((ROOT / source["path"]).read_bytes()).hexdigest(), source["sha256"], source["path"])
        self.assertEqual(builder.serialized(builder.build(ROOT)), self.path.read_bytes())
        # Previously accepted data remain byte-identical; no migration overwrites.
        old = ROOT / "data/comparison/v0.4d/comparison.json"
        self.assertEqual(hashlib.sha256(old.read_bytes()).hexdigest(), "8632a4336d383b3476f852e625a976946dc7c028007369f0a5f846f34b2491d3")

    def test_four_case_identity_scope_and_full_variable_inventories(self):
        expected = {
            "cox2-ibuprofen-experiment": (4472, 15, 43),
            "cox2-ibuprofen-prediction": (4472, 15, 43),
            "cox2-celecoxib-experiment": (4474, 26, 43),
            "cox2-celecoxib-prediction": (4472, 26, 43),
            "cox1-ibuprofen-experiment": (4477, 15, 43),
            "cox1-ibuprofen-prediction": (4461, 15, 43),
            "cox1-celecoxib-experiment": (4371, 26, 43),
            "cox1-celecoxib-prediction": (4461, 26, 43),
        }
        self.assertEqual(set(self.datasets), set(expected))
        all_ids = set()
        for identifier, counts in expected.items():
            d, atoms = self.datasets[identifier], self.atoms[identifier]
            inventory = d["inventory"]
            self.assertEqual(tuple(inventory[k] for k in ("protein_heavy_atoms", "ligand_heavy_atoms", "heme_heavy_atoms")), counts)
            self.assertEqual(len(atoms), sum(counts))
            self.assertEqual(inventory["total_atoms"], sum(counts))
            ids = {a["id"] for a in atoms}
            self.assertEqual(len(ids), len(atoms))
            self.assertFalse(all_ids & ids)
            all_ids |= ids
            self.assertTrue(all(a["id"] == identifier + ":1:" + a["source_atom_id"] for a in atoms))
            self.assertTrue(all(a["element"] not in ("H", "D") for a in atoms))
            self.assertEqual({i["component_id"] for i in d["topology"]["instances"]}, {d["ligand_component_id"], "HEM"})
            self.assertEqual(d["review_status"], "experimental_reference" if d["role"] == "experiment" else "reviewed_for_educational_comparison")
            self.assertNotEqual(d["source"].get("run_id"), "20261202T211155Z-d6261d9c")
            self.assertEqual(d["source"]["species"], "Mus musculus" if d["role"] == "prediction" or identifier.startswith("cox2-") else "Ovis aries")

    def test_every_atom_is_an_unchanged_original_under_one_proper_transform(self):
        for identifier, d in self.datasets.items():
            original = {a["id"]: a for a in self.cifs[identifier][1]}
            rotation = np.array(d["alignment"]["rotation"])
            translation = np.array(d["alignment"]["translation_angstrom"])
            np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=1e-12, rtol=0)
            self.assertAlmostEqual(np.linalg.det(rotation), 1.0, places=12)
            for flag in ("ligand_refit", "coordinate_repair", "reflection", "outlier_rejection"):
                self.assertIs(d["alignment"][flag], False)
            for atom in self.atoms[identifier]:
                source = original[atom["source_atom_id"]]
                for field in ("label_atom_id", "label_comp_id", "label_asym_id", "auth_seq_id", "auth_asym_id"):
                    self.assertEqual(atom[field], source[field])
                self.assertEqual(atom["element"], source["type_symbol"])
                self.assertEqual(atom["occupancy"], float(source["occupancy"]))
                self.assertEqual(atom["b_factor"], float(source["B_iso_or_equiv"]))
                np.testing.assert_array_equal(point(source) @ rotation + translation, atom["xyz"])
            # Distances spanning all drug/HEME atoms and distributed protein atoms
            # are invariant, including distances across component boundaries.
            picked = self.atoms[identifier][::271] + [a for a in self.atoms[identifier] if a["group"] == "HETATM"]
            first = np.array([point(original[a["source_atom_id"]]) for a in picked])
            second = np.array([a["xyz"] for a in picked])
            np.testing.assert_allclose(np.linalg.norm(first[:, None] - first[None, :], axis=2),
                                       np.linalg.norm(second[:, None] - second[None, :], axis=2), atol=1e-12, rtol=0)

    def test_reference_selection_independent_of_predictions_and_altloc_correct(self):
        for identifier, d in self.datasets.items():
            if d["role"] != "experiment":
                continue
            raw = self.cifs[identifier][1]
            candidates = [a for a in raw if a["auth_asym_id"] == "A" and a["type_symbol"] not in ("H", "D")
                          and float(a["occupancy"]) > 0 and ((a["label_asym_id"] == "A" and a["group_PDB"] == "ATOM")
                          or a["label_comp_id"] in (d["ligand_component_id"], "HEM"))]
            groups = defaultdict(list)
            for a in candidates:
                groups[(a["label_asym_id"], a["auth_seq_id"], a["label_comp_id"])].append(a)
            expected = []
            for group in groups.values():
                choices = sorted({a["label_alt_id"] for a in group} - {".", "?"})
                if d["source"]["pdb_id"] == "4PH9":
                    # Preserve the accepted baseline A policy, including the two
                    # residues whose B conformer has slightly higher occupancy.
                    best = "A" if choices else None
                else:
                    best = min(choices, key=lambda alt: (-np.mean([float(a["occupancy"]) for a in group if a["label_alt_id"] == alt]), alt)) if choices else None
                expected += [a["id"] for a in group if a["label_alt_id"] in (".", "?", best)]
            self.assertEqual(set(expected), {a["source_atom_id"] for a in self.atoms[identifier]})
        d = self.datasets["cox1-celecoxib-experiment"]
        ligand = next(i for i in d["topology"]["instances"] if i["component_id"] == "CEL")
        by_id = {a["id"]: a for a in self.atoms[d["id"]]}
        self.assertEqual({by_id[a["id"]]["occupancy"] for a in ligand["atoms"]}, {1.0})
        self.assertTrue(d["source"]["selection"]["alternate_residues"])
        self.assertTrue(all(c.get("caution") and "Atomüberlappung" in c["caution"] for c in d["contacts"]))

    def test_display_alignment_is_sequence_consensus_and_independent_protein_fit(self):
        base_id = "cox2-ibuprofen-experiment"
        base_atoms = {a["source_atom_id"]: a for a in self.atoms[base_id]}
        natural = fasta(ROOT / "data/matrix/v0.5a/proteins/cox2.fasta")[2:]
        for case in self.package["cases"]:
            fitting = self.package["frame"]["reference_fits"][case["pdb_id"]]
            count = 549 if case["enzyme"] == "cox2" else 547
            self.assertEqual(fitting["atom_count"], count)
            pairs = fitting["correspondence"]
            reference = {a["id"]: a for a in self.cifs[case["experiment_id"]][1]}
            x = np.array([point(reference[p["reference_atom_site_id"]]) for p in pairs])
            y = np.array([base_atoms[p["frame_atom_site_id"]]["xyz"] for p in pairs])
            independent = SVDSuperimposer()
            independent.set(y, x)
            independent.run()
            rotation, translation = independent.get_rotran()
            np.testing.assert_allclose(rotation, fitting["rotation"], atol=1e-12, rtol=0)
            np.testing.assert_allclose(translation, fitting["translation_angstrom"], atol=1e-12, rtol=0)
            self.assertAlmostEqual(independent.get_rms(), fitting["protein_ca_display_rmsd_angstrom"], places=12)
            if case["pdb_id"] == "4PH9":
                self.assertEqual([(p["frame_label_seq_id"], p["reference_label_seq_id"]) for p in pairs], [(p, p) for p in range(3, 552)])
                continue
            data = self.cifs[case["experiment_id"]][0]
            ref_sequence = "".join(data["_entity_poly.pdbx_seq_one_letter_code_can"][0].split())
            aligner = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"), open_gap_score=-10, extend_gap_score=-0.5)
            aligner.end_insertion_score = aligner.end_deletion_score = 0
            alignments = aligner.align(natural, ref_sequence)
            all_pairs = [{(int(i) + 3, int(j) + 1) for i, j in zip(*a.indices, strict=True) if i >= 0 and j >= 0} for a in alignments]
            selected = set.intersection(*all_pairs)
            self.assertEqual(selected, {(p["frame_label_seq_id"], p["reference_label_seq_id"]) for p in pairs})
            self.assertEqual(len(alignments), 1 if case["pdb_id"] == "3LN1" else 2)
            if case["enzyme"] == "cox1":
                self.assertEqual({tuple(p) for p in fitting["sequence_alignment"]["excluded_ambiguous_pairs"]},
                                 set.union(*all_pairs) - selected)

    def test_reviewed_rmsds_and_original_fit_are_preserved_by_composition(self):
        expected = {"cox2-ibuprofen": 0.714752161518816, "cox2-celecoxib": 0.5233632031944572,
                    "cox1-ibuprofen": 0.6240298484197552, "cox1-celecoxib": 0.8102406264867875}
        for case in self.package["cases"]:
            ref = {a["source_atom_id"]: a for a in self.atoms[case["experiment_id"]]}
            pred = {a["source_atom_id"]: a for a in self.atoms[case["prediction_id"]]}
            pairs = case["ligand_atom_mapping"]
            self.assertEqual(len(pairs), 15 if case["ligand"] == "ibuprofen" else 26)
            residual = np.array([np.array(pred[p["prediction_atom_site_id"]]["xyz"]) - ref[p["reference_atom_site_id"]]["xyz"] for p in pairs])
            rmsd = float(np.sqrt(np.mean(np.sum(residual ** 2, axis=1))))
            self.assertEqual(case["pose_rmsd_angstrom"], expected[case["id"]])
            self.assertAlmostEqual(rmsd, expected[case["id"]], places=12)
            prediction = self.datasets[case["prediction_id"]]
            self.assertEqual(prediction["pose_rmsd_angstrom"], expected[case["id"]])
            self.assertIsNone(self.datasets[case["experiment_id"]]["pose_rmsd_angstrom"])
            fit = prediction["alignment"]["within_case_reviewed_fit"]
            self.assertEqual(fit["atom_count"], 549 if case["enzyme"] == "cox2" else 548)
            display = self.package["frame"]["reference_fits"][case["pdb_id"]]
            np.testing.assert_array_equal(np.array(fit["rotation"]) @ display["rotation"], prediction["alignment"]["rotation"])
            np.testing.assert_array_equal(np.array(fit["translation_angstrom"]) @ display["rotation"] + display["translation_angstrom"], prediction["alignment"]["translation_angstrom"])

    def test_graph_atom_names_edges_orders_and_charge_are_original(self):
        for identifier, d in self.datasets.items():
            by_id = {a["id"]: a for a in self.atoms[identifier]}
            for instance in d["topology"]["instances"]:
                self.assertEqual(len({a["label_atom_id"] for a in instance["atoms"]}), len(instance["atoms"]))
                for atom in instance["atoms"]:
                    self.assertEqual(atom["xyz"], by_id[atom["id"]]["xyz"])
                    self.assertEqual(atom["source_atom_id"], by_id[atom["id"]]["source_atom_id"])
                if d["role"] == "prediction" and instance["component_id"] != "HEM":
                    mol = next(iter(Chem.SDMolSupplier(str(ROOT / d["source"]["parser_ligand_graph"]["path"]), removeHs=False)))
                    names = [a["label_atom_id"] for a in instance["atoms"]]
                    expected = {tuple(sorted((names[b.GetBeginAtomIdx()], names[b.GetEndAtomIdx()]))):
                                (b.GetBondTypeAsDouble(), b.GetIsAromatic()) for b in mol.GetBonds()}
                    self.assertEqual(Chem.GetFormalCharge(mol), -1 if d["ligand_component_id"] == "IBP" else 0)
                    with np.load(ROOT / d["source"]["processed_typed_arrays"]["path"], allow_pickle=False) as archive:
                        chains, original_atoms = archive["chains"], archive["atoms"]
                        chain = next(c for c in chains if c["name"] == "L")
                        start = int(chain["atom_idx"])
                        self.assertEqual(list(original_atoms["name"][start:start + int(chain["atom_num"]) ]), names)
                else:
                    component = instance["component_id"]
                    path = ROOT / ("data/matrix/v0.5a/source/CEL.cif" if component == "CEL" else f"data/4ph9/0.2a/source/{component}.cif")
                    ccd = MMCIF2Dict(str(path))
                    names = {a["label_atom_id"] for a in instance["atoms"]}
                    expected = {tuple(sorted((a, b))): ({"SING": 1, "DOUB": 2, "TRIP": 3}[order], aromatic == "Y")
                                for a, b, order, aromatic in zip(ccd["_chem_comp_bond.atom_id_1"], ccd["_chem_comp_bond.atom_id_2"],
                                    ccd["_chem_comp_bond.value_order"], ccd["_chem_comp_bond.pdbx_aromatic_flag"], strict=True) if a in names and b in names}
                observed = {tuple(sorted(b["atom_names"])): (b["numeric_order"], b["aromatic"]) for b in instance["bonds"]}
                self.assertEqual(observed, expected)
                self.assertTrue(all(b["a"] in by_id and b["b"] in by_id for b in instance["bonds"]))
                if instance["component_id"] == "HEM":
                    self.assertEqual(sum(bool(b["metal_coordination"]) for b in instance["bonds"]), 4)

    def test_chirality_from_display_coordinates_is_S_or_achiral(self):
        for identifier, d in self.datasets.items():
            instance = next(i for i in d["topology"]["instances"] if i["component_id"] != "HEM")
            mol = Chem.RWMol()
            indices = {}
            for atom in instance["atoms"]:
                new = Chem.Atom(atom["element"])
                new.SetFormalCharge(atom["graph_formal_charge"])
                indices[atom["id"]] = mol.AddAtom(new)
            for bond in instance["bonds"]:
                mol.AddBond(indices[bond["a"]], indices[bond["b"]], {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE, 1.5: Chem.BondType.AROMATIC}[bond["numeric_order"]])
            graph = mol.GetMol()
            Chem.SanitizeMol(graph)
            conf = Chem.Conformer(len(indices))
            for atom in instance["atoms"]:
                conf.SetAtomPosition(indices[atom["id"]], atom["xyz"])
            graph.AddConformer(conf)
            Chem.AssignStereochemistryFrom3D(graph, confId=0, replaceExistingTags=True)
            centers = Chem.FindMolChiralCenters(graph, includeUnassigned=True)
            if d["ligand_component_id"] == "IBP":
                self.assertEqual([label for _, label in centers], ["S"])
                self.assertEqual(d["chirality"]["observed"], "S")
                self.assertEqual(instance["atoms"][centers[0][0]]["id"], d["chirality"]["center_atom_id"])
            else:
                self.assertEqual(centers, [])
                self.assertEqual(d["chirality"]["observed"], "achiral")
                self.assertIsNone(d["chirality"]["center_atom_id"])

    def test_hotspots_have_current_sequence_verified_species_numbering(self):
        sequence = {"Q05769": fasta(ROOT / "data/4ph9/0.2a/source/Q05769.fasta"),
                    "P22437": fasta(ROOT / "data/matrix/v0.5a/source/P22437.fasta"),
                    "P05979": fasta(ROOT / "docs/matrix-runs/20261203T154242Z-18c5c05e/source/P05979.fasta")}
        expected523 = {
            "cox2-ibuprofen-experiment": ("VAL", "492", "524", 509),
            "cox2-ibuprofen-prediction": ("VAL", "492", "492", 509),
            "cox2-celecoxib-experiment": ("VAL", "492", "509", 509),
            "cox2-celecoxib-prediction": ("VAL", "492", "492", 509),
            "cox1-ibuprofen-experiment": ("ILE", "503", "523", 523),
            "cox1-ibuprofen-prediction": ("ILE", "489", "489", 525),
            "cox1-celecoxib-experiment": ("ILE", "492", "523", 523),
            "cox1-celecoxib-prediction": ("ILE", "489", "489", 525),
        }
        for identifier, d in self.datasets.items():
            by_id = {a["id"]: a for a in self.atoms[identifier]}
            for h in d["mapping"]["hotspots"]:
                self.assertEqual(sequence[h["uniprot_accession"]][h["uniprot_position"] - 1], seq1(h["residue_name"]))
                self.assertEqual({by_id[i]["label_seq_id"] for i in h["atom_ids"]}, {h["label_seq_id"]})
                self.assertEqual({by_id[i]["label_comp_id"] for i in h["atom_ids"]}, {h["residue_name"]})
            site = next(h for h in d["mapping"]["hotspots"] if h["id"] == "site523")
            self.assertEqual(tuple(site[k] for k in ("residue_name", "label_seq_id", "auth_seq_id", "uniprot_position")), expected523[identifier])
            site513 = next(h for h in d["mapping"]["hotspots"] if h["id"] == "site513")
            if identifier.startswith("cox1-") and d["role"] == "prediction":
                self.assertEqual((site513["residue_name"], site513["uniprot_position"], site513["historical_id"]), ("GLN", 515, "Gln513"))
        old_source = self.datasets["cox1-ibuprofen-experiment"]["source"]["uniprot_mapping"]
        self.assertEqual(old_source["deposited_database_label_offset"], 19)
        self.assertEqual(old_source["current_uniprot_position_equals_label_plus"], 20)
        # Full-sequence verification, not only an apparently plausible ILE match.
        for identifier in ("cox1-ibuprofen-experiment", "cox1-celecoxib-experiment"):
            source_seq = "".join(self.cifs[identifier][0]["_entity_poly.pdbx_seq_one_letter_code_can"][0].split())
            aligner = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"), open_gap_score=-10, extend_gap_score=-0.5)
            aligner.end_insertion_score = aligner.end_deletion_score = 0
            alignments = aligner.align(source_seq, sequence["P05979"])
            self.assertEqual(len(alignments), 1)
            mapping = {int(i) + 1: int(j) + 1 for i, j in zip(*alignments[0].indices, strict=True) if i >= 0 and j >= 0}
            for h in self.datasets[identifier]["mapping"]["hotspots"]:
                self.assertEqual(mapping[int(h["label_seq_id"])], h["uniprot_position"])

    def test_contacts_are_source_owned_fixed_pairs_with_no_nearest_pair_switch(self):
        for case in self.package["cases"]:
            first, second = [self.datasets[case[role + "_id"]] for role in ("experiment", "prediction")]
            self.assertEqual([c["id"] for c in first["contacts"]], [c["id"] for c in second["contacts"]])
            atom_mapping = {m["reference_atom_name"]: m["prediction_atom_name"] for m in case["ligand_atom_mapping"]}
            for ref, pred in zip(first["contacts"], second["contacts"], strict=True):
                self.assertEqual(ref["protein_atom_name"], pred["protein_atom_name"])
                self.assertEqual(atom_mapping[ref["ligand_atom_name"]], pred["ligand_atom_name"])
            for d in (first, second):
                by_id = {a["id"]: a for a in self.atoms[d["id"]]}
                hotspots = {h["id"]: h for h in d["mapping"]["hotspots"]}
                for contact in d["contacts"]:
                    p, l = by_id[contact["protein_atom_id"]], by_id[contact["ligand_atom_id"]]
                    self.assertEqual(p["group"], "ATOM")
                    self.assertEqual(l["label_comp_id"], "LIG1" if d["role"] == "prediction" else d["ligand_component_id"])
                    self.assertIn(p["id"], hotspots[contact["hotspot_id"]]["atom_ids"])
                    self.assertAlmostEqual(float(np.linalg.norm(np.array(p["xyz"]) - l["xyz"])), contact["distance_angstrom"], places=13)
                self.assertFalse(d["ligand_chemistry"]["experimental_protonation_assigned"])
                self.assertTrue(any("Häm" in text for text in d["limitations"]))
        cox1_cel = self.datasets["cox1-celecoxib-prediction"]
        self.assertTrue(any("O···O" in text for text in cox1_cel["limitations"]))
        self.assertTrue(any("2,65" in text for text in cox1_cel["limitations"]))


if __name__ == "__main__":
    unittest.main()
