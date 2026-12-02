"""Offline scientific/preflight rejection tests for the NOT RUN V0.4a pilot.

Tampered packages receive matching replacement hashes deliberately: the
validator must reject them using original data and chemistry, not checksums only.
No model, MSA service, download, GPU or network is invoked.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "data/pilots/4ph9-boltz2/v0.4a"


def module(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


builder = module("build_pilot_4ph9")
validator = module("validate_pilot_4ph9")


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def rehash(package):
    """An internally consistent forged manifest is not scientific validation."""
    path = package / "pilot-manifest.json"
    manifest = read(path)
    for entry in manifest["generated_files"]:
        content = (package / entry["path"]).read_bytes()
        entry.update(bytes=len(content), sha256=hashlib.sha256(content).hexdigest())
    write(path, manifest)


class TestPilotPreparation(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.package = Path(self.temp.name) / "pilot"
        shutil.copytree(PACKAGE, self.package)

    def alter(self, name, mutate):
        path = self.package / name
        data = read(path)
        mutate(data)
        write(path, data)
        rehash(self.package)

    def test_valid_preparation_never_claims_an_executed_result(self):
        result = validator.validate(package=self.package)
        self.assertTrue(result["input_ready"])
        self.assertFalse(result["runnable"])
        self.assertFalse(result["result_ready"])
        self.assertEqual(result["status"], "not_run")
        self.assertGreaterEqual(len(result["blockers"]), 3)

    def test_deterministic_rebuild_matches_the_versioned_package(self):
        first = Path(self.temp.name) / "first"
        second = Path(self.temp.name) / "second"
        builder.build(output=first)
        builder.build(output=second)
        for name in sorted(p.name for p in first.iterdir()):
            self.assertEqual((first / name).read_bytes(), (second / name).read_bytes(), name)
            self.assertEqual((first / name).read_bytes(), (PACKAGE / name).read_bytes(), name)
        self.assertTrue(builder.build(output=PACKAGE, check=True)["byte_identical"])

    def test_changed_original_source_stops_before_writing(self):
        root = Path(self.temp.name) / "changed-source"
        source = root / builder.SOURCE
        source.mkdir(parents=True)
        for name in builder.EXPECTED_SOURCES:
            shutil.copyfile(ROOT / builder.SOURCE / name, source / name)
        original = (source / "4PH9.cif").read_bytes()
        (source / "4PH9.cif").write_bytes(original + b"\n")
        output = root / "would-be-output"
        with self.assertRaisesRegex(ValueError, "Pinned source hash mismatch"):
            builder.build(root=root, output=output)
        self.assertFalse(output.exists())

    def test_consistent_forged_sequence_is_rejected_against_original(self):
        path = self.package / "input.yaml"
        data = read(path)
        sequence = data["sequences"][0]["protein"]["sequence"]
        replacement = sequence[:2] + ("A" if sequence[2] != "A" else "V") + sequence[3:]
        data["sequences"][0]["protein"]["sequence"] = replacement
        write(path, data)
        (self.package / "protein.fasta").write_text(">forged-same-length-construct\n" + replacement + "\n", encoding="utf-8")
        rehash(self.package)
        with self.assertRaisesRegex(ValueError, "original experimental construct"):
            validator.validate(package=self.package)

    def test_r_enantiomer_is_rejected_even_with_matching_hashes(self):
        self.alter("input.yaml", lambda data: data["sequences"][1]["ligand"].update(
            smiles=data["sequences"][1]["ligand"]["smiles"].replace("[C@H]", "[C@@H]")))
        with self.assertRaisesRegex(ValueError, "stereochemistry must be explicit S"):
            validator.validate(package=self.package)

    def test_undeclared_protonation_change_is_rejected(self):
        self.alter("input.yaml", lambda data: data["sequences"][1]["ligand"].update(
            smiles=data["sequences"][1]["ligand"]["smiles"].replace("[O-]", "O")))
        with self.assertRaisesRegex(ValueError, "declared carboxylate charge"):
            validator.validate(package=self.package)

    def test_reference_hints_and_single_sequence_shortcut_are_rejected(self):
        original = (self.package / "input.yaml").read_bytes()
        for forbidden in ("templates", "constraints"):
            with self.subTest(field=forbidden):
                (self.package / "input.yaml").write_bytes(original)
                self.alter("input.yaml", lambda data: data.update({forbidden: []}))
                with self.assertRaisesRegex(ValueError, "No properties, templates or constraints"):
                    validator.validate(package=self.package)
        (self.package / "input.yaml").write_bytes(original)
        self.alter("input.yaml", lambda data: data["sequences"][0]["protein"].update(msa="empty"))
        with self.assertRaisesRegex(ValueError, "MSA-server input"):
            validator.validate(package=self.package)

    def test_fit_coordinates_and_atom_selection_are_checked_against_source(self):
        original = (self.package / "comparison.json").read_bytes()
        self.alter("comparison.json", lambda data: data["fit"]["reference_points"][0].update(
            xyz_angstrom=[0.0, 0.0, 0.0]))
        with self.assertRaisesRegex(ValueError, "unchanged original protein atoms"):
            validator.validate(package=self.package)
        (self.package / "comparison.json").write_bytes(original)
        self.alter("comparison.json", lambda data: data["fit"].update(ligand_in_fit=True))
        with self.assertRaisesRegex(ValueError, "never ligand atoms"):
            validator.validate(package=self.package)

    def test_fabricated_execution_or_metrics_are_rejected(self):
        record = (self.package / "run-record.template.json").read_bytes()
        self.alter("run-record.template.json", lambda data: data.update(status="completed"))
        with self.assertRaisesRegex(ValueError, "cannot be passed off as executed data"):
            validator.validate(package=self.package)
        (self.package / "run-record.template.json").write_bytes(record)
        self.alter("comparison.json", lambda data: data["metrics"].update(ligand_pose_rmsd_angstrom=0.1))
        with self.assertRaisesRegex(ValueError, "No comparison metric is available"):
            validator.validate(package=self.package)

    def test_require_runnable_has_distinct_pending_exit_code(self):
        process = subprocess.run([sys.executable, str(ROOT / "scripts/validate_pilot_4ph9.py"),
                                  "--require-runnable"], capture_output=True, text=True, check=False)
        self.assertEqual(process.returncode, 2, process.stderr)
        self.assertTrue(json.loads(process.stdout)["input_ready"])
        self.assertFalse(json.loads(process.stdout)["runnable"])


if __name__ == "__main__":
    unittest.main()
