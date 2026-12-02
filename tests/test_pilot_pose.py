"""Synthetic coordinate-screen tests; none of these fixtures is a Boltz run."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("check_pilot_pose", ROOT / "scripts/check_pilot_pose.py")
checker = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checker)


def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")


def synthetic_fixture(run):
    """Chemically meaningful drug XYZ, deliberately minimal fake protein/heme."""
    run.mkdir()
    drug = Chem.AddHs(Chem.MolFromSmiles(checker.EXPECTED_SMILES))
    if AllChem.EmbedMolecule(drug, randomSeed=4211) != 0:
        raise RuntimeError("Synthetic test conformer did not embed")
    drug = Chem.RemoveHs(drug)
    sdf = run / "chemistry/parsed-LIG1.sdf"
    sdf.parent.mkdir()
    with Chem.SDWriter(str(sdf)) as writer:
        writer.write(drug)
    dump(run / "input.yaml", {"version": 1, "sequences": [
        {"protein": {"id": "A", "sequence": "A"}},
        {"ligand": {"id": "L", "smiles": checker.EXPECTED_SMILES}},
        {"ligand": {"id": "H", "ccd": "HEM"}}]})
    dump(run / "parser-check.json", {"ligand_component": "LIG1", "generated_components": {
        "LIG1": {"path": "chemistry/parsed-LIG1.sdf", "sha256": checker.digest(sdf)}}})
    names = [f"{atom.GetSymbol()}{atom.GetIdx() + 1}" for atom in drug.GetAtoms()]
    atoms = np.array([("CA",)] + [(n,) for n in names] + [("FE",)], dtype=[("name", "U4")])
    residues = np.array([("ALA", 0, 1), ("LIG1", 1, 15), ("HEM", 16, 1)],
                        dtype=[("name", "U5"), ("atom_idx", "i4"), ("atom_num", "i4")])
    chains = np.array([("A", 0, 0, 1, 0, 1), ("L", 1, 1, 15, 1, 1), ("H", 2, 16, 1, 2, 1)],
                      dtype=[("name", "U5"), ("asym_id", "i4"), ("atom_idx", "i4"),
                             ("atom_num", "i4"), ("res_idx", "i4"), ("res_num", "i4")])
    bonds = np.array([(1, 1, 1, 1, b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1, checker.BOND_CODES[b.GetBondType()])
                      for b in drug.GetBonds()], dtype=[("chain_1", "i4"), ("chain_2", "i4"),
                        ("res_1", "i4"), ("res_2", "i4"), ("atom_1", "i4"), ("atom_2", "i4"), ("type", "i1")])
    structure = run / checker.STRUCTURE
    structure.parent.mkdir(parents=True)
    np.savez_compressed(structure, atoms=atoms, residues=residues, chains=chains, bonds=bonds, pocket=None)
    return drug, names


def write_prediction(run, drug, names, xyz=None, protein_xyz=(100, 100, 100), elements=None):
    xyz = np.asarray(drug.GetConformer().GetPositions()) if xyz is None else xyz
    elements = [a.GetSymbol() for a in drug.GetAtoms()] if elements is None else elements
    rows = [("A", "CA", "ALA", "1", "C", *protein_xyz)]
    rows.extend(("L", name, "LIG1", ".", element, *point)
                for name, element, point in zip(names, elements, xyz, strict=True))
    rows.append(("H", "FE", "HEM", ".", "Fe", 120, 120, 120))
    fields = ("label_asym_id", "label_atom_id", "label_comp_id", "label_seq_id",
              "type_symbol", "Cartn_x", "Cartn_y", "Cartn_z")
    path = run / checker.PREDICTION
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("data_SYNTHETIC_TEST_ONLY\n#\nloop_\n" + "\n".join("_atom_site." + key for key in fields)
                    + "\n" + "\n".join(" ".join(str(x) for x in row) for row in rows) + "\n#\n")


class TestPilotPose(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.run = Path(self.temp.name) / "run"
        self.drug, self.names = synthetic_fixture(self.run)
        write_prediction(self.run, self.drug, self.names)

    def test_correct_stereo_passes_screen_but_never_scientific_release(self):
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "passed", result["issues"])
        self.assertEqual(result["observed_ligand_cip"], ["S"])
        self.assertTrue(result["basic_pose_checks_passed"])
        self.assertTrue(result["stereochemistry"]["assignment_methods_agree"])
        self.assertEqual(result["scientific_review"], "pending")
        self.assertFalse(result["result_ready"])
        self.assertFalse(result["app_import_ready"])
        self.assertEqual(checker.exit_code(result), 0)
        # pocket=None is intentionally present: successful screening proves it
        # was not loaded as a pickle/object array.

    def test_input_S_tags_cannot_hide_predicted_R_coordinates(self):
        xyz = np.array(self.drug.GetConformer().GetPositions())
        xyz[:, 0] *= -1
        write_prediction(self.run, self.drug, self.names, xyz)
        sdf = self.run / "chemistry/parsed-LIG1.sdf"
        before = checker.digest(sdf)
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "blocked", result["issues"])
        self.assertEqual(result["observed_ligand_cip"], ["R"])
        self.assertEqual(result["expected_ligand_cip"], ["S"])
        self.assertEqual(result["stereochemistry"]["alternate_3d_assignment"], "R")
        self.assertLess(result["stereochemistry"]["predicted_geometry"]["normalized_determinant"], 0)
        self.assertEqual(checker.digest(sdf), before)
        self.assertEqual(checker.exit_code(result), 2)

    def test_duplicated_prediction_atom_mapping_is_rejected(self):
        names = list(self.names)
        names[-1] = names[0]
        write_prediction(self.run, self.drug, names)
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "error")
        self.assertEqual(checker.exit_code(result), 1)

    def test_changed_elements_cannot_be_mapped_by_name_alone(self):
        elements = [a.GetSymbol() for a in self.drug.GetAtoms()]
        elements[0] = "N"
        write_prediction(self.run, self.drug, self.names, elements=elements)
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "error")
        self.assertIn("Elementzuordnung", result["issues"][0])

    def test_processed_bond_graph_must_match_input(self):
        path = self.run / checker.STRUCTURE
        data = checker.typed_structure(path)
        data["bonds"][0]["type"] = 2
        np.savez_compressed(path, **data, pocket=None)
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "error")
        self.assertIn("Bindungen", result["issues"][0])

    def test_required_object_array_is_rejected(self):
        path = self.run / checker.STRUCTURE
        data = checker.typed_structure(path)
        data["bonds"] = np.array([None], dtype=object)
        np.savez_compressed(path, **data, pocket=None)
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "error")
        self.assertIn("allow_pickle=False", result["issues"][0])

    def test_planar_or_collapsed_stereocentre_cannot_pass(self):
        xyz = np.array(self.drug.GetConformer().GetPositions())
        xyz[:, 2] = 0
        write_prediction(self.run, self.drug, self.names, xyz)
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "blocked")
        self.assertEqual(result["stereochemistry"]["predicted_geometry"]["normalized_determinant"], 0)
        self.assertTrue(any("planar" in x for x in result["issues"]))

    def test_collapsed_bond_is_a_geometry_warning(self):
        xyz = np.array(self.drug.GetConformer().GetPositions())
        xyz[0] = xyz[1]
        write_prediction(self.run, self.drug, self.names, xyz)
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "blocked")
        self.assertTrue(result["geometry"]["flagged_bonds"])

    def test_gross_protein_overlap_is_blocked_even_with_correct_stereo(self):
        xyz = np.array(self.drug.GetConformer().GetPositions())
        write_prediction(self.run, self.drug, self.names, protein_xyz=xyz[0])
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "blocked")
        self.assertEqual(result["observed_ligand_cip"], ["S"])
        self.assertGreater(result["geometry"]["ligand_protein_gross_overlap_count"], 0)

    def test_nonfinite_prediction_coordinates_are_rejected(self):
        xyz = np.array(self.drug.GetConformer().GetPositions())
        xyz[0, 0] = np.nan
        write_prediction(self.run, self.drug, self.names, xyz)
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "error")
        self.assertIn("nicht endliche", result["issues"][0])

    def test_other_input_enantiomer_is_outside_declared_profile(self):
        path = self.run / "input.yaml"
        inp = json.loads(path.read_text())
        inp["sequences"][1]["ligand"]["smiles"] = checker.EXPECTED_SMILES.replace("@H", "@@H")
        dump(path, inp)
        result = checker.check_pose(self.run)
        self.assertEqual(result["status"], "error")
        self.assertIn("S-Ibuprofen-Carboxylat", result["issues"][0])


if __name__ == "__main__":
    unittest.main()
