"""Synthetic geometry fixtures, explicitly not predictions or valid run returns."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import check_matrix_pose as checker


def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")


def synthetic_fixture(run, *, ibuprofen=False):
    """One real chemical graph plus a deliberately fake one-atom protein/heme."""
    run.mkdir()
    smiles = checker.pilot.EXPECTED_SMILES if ibuprofen else checker.CELECOXIB_SMILES
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(mol, randomSeed=7213) != 0:
        raise RuntimeError("Synthetic chemistry fixture could not embed")
    mol = Chem.RemoveHs(mol)
    n = mol.GetNumAtoms()
    sdf = run / "chemistry/parsed-LIG1.sdf"
    sdf.parent.mkdir()
    with Chem.SDWriter(str(sdf)) as writer:
        writer.write(mol)
    inp = {"version": 1, "sequences": [
        {"protein": {"id": "A", "sequence": "A", "msa": "msa/input_0.csv"}},
        {"ligand": {"id": "L", "smiles": smiles}},
        {"ligand": {"id": "H", "ccd": "HEM"}}]}
    dump(run / "input.yaml", inp)
    dump(run / "parser-check.json", {"ligand_component": "LIG1", "generated_components": {
        "LIG1": {"path": "chemistry/parsed-LIG1.sdf", "sha256": checker.digest(sdf)}}})
    names = [f"{a.GetSymbol()}{a.GetIdx() + 1}" for a in mol.GetAtoms()]
    atoms = np.array([("CA",)] + [(name,) for name in names] + [("FE",)], dtype=[("name", "U4")])
    residues = np.array([("ALA", 0, 1), ("LIG1", 1, n), ("HEM", n + 1, 1)],
                        dtype=[("name", "U5"), ("atom_idx", "i4"), ("atom_num", "i4")])
    chains = np.array([("A", 0, 0, 1, 0, 1), ("L", 1, 1, n, 1, 1), ("H", 2, n + 1, 1, 2, 1)],
                      dtype=[("name", "U5"), ("asym_id", "i4"), ("atom_idx", "i4"),
                             ("atom_num", "i4"), ("res_idx", "i4"), ("res_num", "i4")])
    bonds = np.array([(1, 1, 1, 1, b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1,
                       checker.BOND_CODES[b.GetBondType()]) for b in mol.GetBonds()],
                     dtype=[("chain_1", "i4"), ("chain_2", "i4"), ("res_1", "i4"), ("res_2", "i4"),
                            ("atom_1", "i4"), ("atom_2", "i4"), ("type", "i1")])
    path = run / checker.STRUCTURE
    path.parent.mkdir(parents=True)
    np.savez_compressed(path, atoms=atoms, residues=residues, chains=chains, bonds=bonds, pocket=None)
    # Only matrix.verify is patched in these isolated chemistry tests. Production
    # package identity remains the responsibility of the real verify function.
    spec = {"input": copy.deepcopy(inp), "manifest_sha256": "synthetic-test-only",
            "manifest": {"input_sha256": checker.digest(run / "input.yaml"),
                         "ligand": {"smiles": smiles}}}
    return mol, names, spec


def write_prediction(run, mol, names, *, coordinates=None, protein_xyz=(100, 100, 100), elements=None):
    coordinates = np.asarray(mol.GetConformer().GetPositions()) if coordinates is None else coordinates
    elements = [a.GetSymbol() for a in mol.GetAtoms()] if elements is None else elements
    rows = [("A", "CA", "ALA", "1", "C", *protein_xyz)]
    rows.extend(("L", name, "LIG1", ".", element, *point)
                for name, element, point in zip(names, elements, coordinates, strict=True))
    rows.append(("H", "FE", "HEM", ".", "Fe", 120, 120, 120))
    fields = ("label_asym_id", "label_atom_id", "label_comp_id", "label_seq_id",
              "type_symbol", "Cartn_x", "Cartn_y", "Cartn_z")
    path = run / checker.PREDICTION
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("data_SYNTHETIC_MATRIX_TEST_ONLY\n#\nloop_\n"
                    + "\n".join("_atom_site." + key for key in fields) + "\n"
                    + "\n".join(" ".join(str(x) for x in row) for row in rows) + "\n#\n")


class TestMatrixPose(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="COX_SYNTHETIC_MATRIX_")
        self.addCleanup(self.temp.cleanup)
        self.run = Path(self.temp.name) / "run"
        self.mol, self.names, self.spec = synthetic_fixture(self.run)
        write_prediction(self.run, self.mol, self.names)

    def check(self, system="cox2-celecoxib"):
        with patch.object(checker.matrix, "verify", return_value=self.spec) as verify:
            result = checker.check_pose(self.run, system)
            verify.assert_called_once_with(system)
        return result

    def test_valid_cel_is_achiral_and_passes_only_limited_screen(self):
        before = checker.digest(self.run / checker.PREDICTION)
        for system in ("cox2-celecoxib", "cox1-celecoxib"):
            result = self.check(system)
            self.assertEqual(result["status"], "passed", result["issues"])
            self.assertEqual(result["schema"], "cox-matrix-pose-check")
            self.assertEqual(result["system"], system)
            self.assertEqual(result["mapping"]["heavy_atoms"], 26)
            self.assertEqual(result["mapping"]["bonds"], 28)
            self.assertEqual(result["mapping"]["formal_charge"], 0)
            self.assertEqual(result["expected_ligand_cip"], [])
            self.assertEqual(len(result["geometry"]["aromatic_ring_planarity"]), 3)
            self.assertFalse(result["app_import_ready"])
            self.assertFalse(result["result_ready"])
            self.assertEqual(result["scientific_review"], "pending")
            self.assertEqual(checker.exit_code(result), 0)
            self.assertTrue(result["original_coordinates_unchanged"])
        self.assertEqual(checker.digest(self.run / checker.PREDICTION), before)
        # Optional object-valued pocket=None was present and was not loaded.

    def test_changed_protein_input_is_rejected_before_drug_check(self):
        inp = copy.deepcopy(self.spec["input"])
        inp["sequences"][0]["protein"]["sequence"] = "G"
        dump(self.run / "input.yaml", inp)
        result = self.check()
        self.assertEqual(result["status"], "error")
        self.assertIn("COX-Kombination", result["issues"][0])

    def test_unverified_frozen_package_cannot_pass(self):
        with patch.object(checker.matrix, "verify", side_effect=ValueError("changed frozen package")):
            result = checker.check_pose(self.run, "cox2-celecoxib")
        self.assertEqual(result["status"], "error")
        self.assertFalse(result["basic_pose_checks_passed"])
        self.assertEqual(checker.exit_code(result), 1)

    def test_wrong_parsed_drug_is_rejected_even_with_matching_sdf_hash(self):
        path = self.run / "chemistry/parsed-LIG1.sdf"
        with Chem.SDWriter(str(path)) as writer:
            writer.write(Chem.MolFromSmiles(checker.pilot.EXPECTED_SMILES))
        parser = json.loads((self.run / "parser-check.json").read_text())
        parser["generated_components"]["LIG1"]["sha256"] = checker.digest(path)
        dump(self.run / "parser-check.json", parser)
        result = self.check()
        self.assertEqual(result["status"], "error")
        self.assertIn("Celecoxib", result["issues"][0])

    def test_processed_graph_change_is_rejected(self):
        path = self.run / checker.STRUCTURE
        data = checker.typed_structure(path)
        data["bonds"][0]["type"] = 2
        np.savez_compressed(path, **data, pocket=None)
        result = self.check()
        self.assertEqual(result["status"], "error")
        self.assertIn("Bindungen", result["issues"][0])

    def test_atom_name_alone_cannot_hide_changed_element(self):
        elements = [a.GetSymbol() for a in self.mol.GetAtoms()]
        elements[0] = "N"
        write_prediction(self.run, self.mol, self.names, elements=elements)
        result = self.check()
        self.assertEqual(result["status"], "error")
        self.assertIn("Elementzuordnung", result["issues"][0])

    def test_bond_collapse_blocks_without_changing_original_coordinates(self):
        xyz = np.array(self.mol.GetConformer().GetPositions())
        xyz[0] = xyz[1]
        write_prediction(self.run, self.mol, self.names, coordinates=xyz)
        before = checker.digest(self.run / checker.PREDICTION)
        result = self.check()
        self.assertEqual(result["status"], "blocked")
        self.assertTrue(result["geometry"]["flagged_bonds"])
        self.assertEqual(checker.exit_code(result), 2)
        self.assertEqual(checker.digest(self.run / checker.PREDICTION), before)

    def test_collapsed_nonbonded_fluorines_are_detected(self):
        fluorines = [a.GetIdx() for a in self.mol.GetAtoms() if a.GetSymbol() == "F"]
        xyz = np.array(self.mol.GetConformer().GetPositions())
        xyz[fluorines[0]] = xyz[fluorines[1]]
        write_prediction(self.run, self.mol, self.names, coordinates=xyz)
        result = self.check()
        self.assertEqual(result["status"], "blocked")
        self.assertTrue(result["geometry"]["flagged_ligand_nonbonded_pairs"])

    def test_gross_overlap_with_protein_is_blocked(self):
        xyz = np.array(self.mol.GetConformer().GetPositions())
        write_prediction(self.run, self.mol, self.names, protein_xyz=xyz[0])
        result = self.check()
        self.assertEqual(result["status"], "blocked")
        self.assertGreater(result["geometry"]["ligand_protein_gross_overlap_count"], 0)

    def test_required_object_array_is_rejected(self):
        path = self.run / checker.STRUCTURE
        data = checker.typed_structure(path)
        data["bonds"] = np.array([None], dtype=object)
        np.savez_compressed(path, **data, pocket=None)
        result = self.check()
        self.assertEqual(result["status"], "error")
        self.assertIn("allow_pickle=False", result["issues"][0])

    def test_nonfinite_coordinates_are_rejected(self):
        xyz = np.array(self.mol.GetConformer().GetPositions())
        xyz[0, 0] = np.nan
        write_prediction(self.run, self.mol, self.names, coordinates=xyz)
        result = self.check()
        self.assertEqual(result["status"], "error")
        self.assertIn("nicht endliche", result["issues"][0])

    def test_ibuprofen_delegates_real_stereo_check_after_exact_input_guard(self):
        self.run = Path(self.temp.name) / "ibuprofen"
        self.mol, self.names, self.spec = synthetic_fixture(self.run, ibuprofen=True)
        write_prediction(self.run, self.mol, self.names)
        good = self.check("cox1-ibuprofen")
        self.assertEqual(good["status"], "passed", good["issues"])
        self.assertEqual(good["observed_ligand_cip"], ["S"])
        self.assertEqual(good["schema"], "cox-matrix-pose-check")
        xyz = np.array(self.mol.GetConformer().GetPositions())
        xyz[:, 0] *= -1
        write_prediction(self.run, self.mol, self.names, coordinates=xyz)
        bad = self.check("cox1-ibuprofen")
        self.assertEqual(bad["status"], "blocked", bad["issues"])
        self.assertEqual(bad["observed_ligand_cip"], ["R"])
        self.assertFalse(bad["app_import_ready"])


if __name__ == "__main__":
    unittest.main()
