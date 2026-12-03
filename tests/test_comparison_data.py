"""Fixed-data invariants protecting the educational first/second-run comparison."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_comparison_data as builder
from review_pilot_20261202 import cif_atoms, xyz, one_sdf, stereo_from_xyz, chiral_records


class ComparisonDataTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = ROOT / builder.OUT / "comparison.json"
        cls.document = json.loads(cls.path.read_text())
        cls.datasets = {d["id"]: d for d in cls.document["datasets"]}
        cls.atoms = {key: builder.expand_atoms(d["structure"]) for key, d in cls.datasets.items()}
        cls.reports = {key: json.loads((ROOT / "docs/pilots" / spec["run_id"] / "scientific-review.json").read_text())
                       for key, spec in builder.RUNS.items()}

    def test_committed_dataset_reproduces_without_scratch_or_network(self):
        rebuilt = builder.build(ROOT)
        serialized = json.dumps(rebuilt, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n"
        self.assertEqual(serialized, self.path.read_text(encoding="utf-8"))

    def test_stereo_error_cannot_be_confused_with_an_approved_S_pose(self):
        first, second = self.datasets["run1"], self.datasets["run2"]
        self.assertEqual(first["review_status"], "error_example_only")
        self.assertFalse(first["scientific_approval_as_S_pose"])
        self.assertIsNone(first["pose_rmsd_angstrom"])
        self.assertFalse(first["chirality"]["matches_expected"])
        self.assertEqual(second["review_status"], "reviewed_S_pose_comparison")
        self.assertTrue(second["scientific_approval_as_S_pose"])
        self.assertTrue(second["chirality"]["matches_expected"])
        self.assertAlmostEqual(second["pose_rmsd_angstrom"], 0.714752161518816, places=14)
        # No stereo-ignored diagnostic RMSD is promoted to a UI comparison metric.
        self.assertNotIn("diagnostic_stereo_unrestricted_min_rmsd_angstrom", self.path.read_text())

    def test_rendered_coordinate_handedness_matches_original_not_input_tags(self):
        graph = one_sdf(ROOT / builder.SHARED_SOURCE / "parsed-LIG1.sdf")
        for key in ("run1", "run2"):
            ligand = next(i for i in self.datasets[key]["topology"]["instances"] if i["component_id"] == "IBP")
            names = [a["label_atom_id"] for a in ligand["atoms"]]
            coords = np.array([a["xyz"] for a in ligand["atoms"]])
            actual = chiral_records(stereo_from_xyz(graph, coords), names)
            self.assertEqual(actual, [{"index_zero_based": 8, "atom_name": "C32", "cip": "R" if key == "run1" else "S"}])
            stereo = self.datasets[key]["chirality"]
            by_id = {a["id"]: a for a in ligand["atoms"]}
            self.assertEqual(by_id[stereo["center_atom_id"]]["label_atom_id"], "C32")
            self.assertEqual([by_id[i]["label_atom_id"] for i in stereo["priority_heavy_atom_ids"]], ["C20", "C26", "C31"])
        ref_graph = one_sdf(ROOT / builder.REFERENCE / "ibuprofen-A601.sdf")
        self.assertEqual(chiral_records(stereo_from_xyz(ref_graph, ref_graph.GetConformer().GetPositions()),
                                       [a.GetProp("ccd_atom_id") for a in ref_graph.GetAtoms()]),
                         [{"index_zero_based": 5, "atom_name": "C6", "cip": "S"}])

    def test_every_prediction_atom_uses_one_proper_transform(self):
        for key, spec in builder.RUNS.items():
            original = cif_atoms(ROOT / spec["prediction"])
            displayed = self.atoms[key]
            alignment = self.datasets[key]["alignment"]
            rotation = np.array(alignment["rotation"])
            translation = np.array(alignment["translation_angstrom"])
            self.assertEqual(alignment["atom_count"], 549)
            self.assertFalse(alignment["expression_tags_in_fit"])
            self.assertFalse(alignment["ligand_in_fit_or_separately_fitted"])
            np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=3e-15, rtol=0)
            self.assertAlmostEqual(np.linalg.det(rotation), 1.0, places=14)
            self.assertEqual(len(original), len(displayed))
            for source, atom in zip(original, displayed, strict=True):
                self.assertEqual(source["id"], atom["source_atom_id"])
                self.assertEqual(source["label_atom_id"], atom["label_atom_id"])
                self.assertEqual(source["label_comp_id"], atom["label_comp_id"])
                self.assertEqual(source["auth_asym_id"], atom["auth_asym_id"])
                self.assertEqual(source["auth_seq_id"], atom["auth_seq_id"])
                np.testing.assert_array_equal(xyz(source) @ rotation + translation, atom["xyz"])
            # Distances across protein, ligand and heme are all invariant.
            picks = [0, 1, 200, 3000, 4472, 4480, 4484, 4487, 4529]
            original_points = np.array([xyz(original[i]) for i in picks])
            display_points = np.array([displayed[i]["xyz"] for i in picks])
            np.testing.assert_allclose(np.linalg.norm(original_points[:, None] - original_points[None, :], axis=2),
                                       np.linalg.norm(display_points[:, None] - display_points[None, :], axis=2),
                                       atol=1e-12, rtol=0)

    def test_reference_is_unmodified_A_with_one_conformer_no_fabricated_partner(self):
        source = json.loads((ROOT / builder.REFERENCE / "structure.json").read_text())
        selected = [a for a in source["atoms"] if a["model"] == "1" and a["alt_id"] in (None, "A")
                    and a["auth_asym_id"] == "A"
                    and (a["group"] == "ATOM" or a["label_comp_id"] in ("IBP", "HEM"))]
        self.assertEqual(len(selected), 4530)
        for original, atom in zip(selected, self.atoms["experiment"], strict=True):
            for field in ["id", "model", "insertion_code", *builder.ATOM_COLUMNS]:
                self.assertEqual(original[field], atom[field])
        for key in ("run1", "run2"):
            self.assertEqual({a["label_asym_id"] for a in self.atoms[key]}, {"A", "L", "H"})
            self.assertEqual(sum(a["group"] == "ATOM" for a in self.atoms[key]), 4472)

    def test_topology_contacts_and_chiral_centers_are_model_local(self):
        id_sets = {key: {a["id"] for a in atoms} for key, atoms in self.atoms.items()}
        self.assertFalse(id_sets["run1"] & id_sets["run2"])
        self.assertFalse(id_sets["run1"] & id_sets["experiment"])
        for key, dataset in self.datasets.items():
            by_id = {a["id"]: a for a in self.atoms[key]}
            self.assertEqual(len(by_id), 4530)
            for instance in dataset["topology"]["instances"]:
                component_ids = {a["id"] for a in instance["atoms"]}
                self.assertEqual(len(component_ids), 15 if instance["component_id"] == "IBP" else 43)
                self.assertEqual(len(instance["bonds"]), 15 if instance["component_id"] == "IBP" else 50)
                for atom in instance["atoms"]:
                    self.assertEqual(atom["xyz"], by_id[atom["id"]]["xyz"])
                    self.assertEqual(atom["label_atom_id"], by_id[atom["id"]]["label_atom_id"])
                for bond in instance["bonds"]:
                    self.assertIn(bond["a"], component_ids)
                    self.assertIn(bond["b"], component_ids)
            if key != "experiment":
                ligand = next(i for i in dataset["topology"]["instances"] if i["component_id"] == "IBP")
                self.assertEqual(ligand["source_component_id"], "LIG1")
                self.assertTrue(all(by_id[a["id"]]["label_comp_id"] == "LIG1" for a in ligand["atoms"]))
            for contact in dataset["contacts"]:
                a, b = by_id[contact["protein_atom_id"]], by_id[contact["ligand_atom_id"]]
                self.assertEqual(a["label_atom_id"], {"arg120": "NH2", "tyr355": "OH"}[contact["id"]])
                self.assertEqual(b["label_atom_id"], "O2" if key == "experiment" else "O19")
                self.assertAlmostEqual(float(np.linalg.norm(np.array(a["xyz"]) - b["xyz"])), contact["distance_angstrom"], places=13)
                self.assertEqual(contact["reference_ligand_atom_name"], "O2")

    def test_second_run_RMSD_comes_from_reviewed_correspondence_and_whole_protein_fit(self):
        atoms = {a["source_atom_id"]: a for a in self.atoms["run2"]}
        reference = {a["source_atom_id"]: a for a in self.atoms["experiment"]}
        mapping = self.reports["run2"]["ligand_comparison"]["chirality_respecting_atom_mapping"]
        squared = [np.sum((np.array(atoms[row["prediction_atom_site_id"]]["xyz"]) - reference[row["reference_atom_site_id"]]["xyz"]) ** 2)
                   for row in mapping]
        self.assertEqual(len(squared), 15)
        self.assertAlmostEqual(float(np.sqrt(np.mean(squared))), self.datasets["run2"]["pose_rmsd_angstrom"], places=14)
        # Displaying a better chirality result must not imply all metrics improve.
        self.assertLess(self.datasets["run2"]["metrics"]["ligand_plddt"], self.datasets["run1"]["metrics"]["ligand_plddt"])
        self.assertGreater(self.datasets["run2"]["metrics"]["Fe_His_auth_A389_NE2_angstrom"], 2.8)


if __name__ == "__main__":
    unittest.main()
