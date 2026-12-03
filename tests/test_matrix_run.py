"""Offline failure-path integration; no GPU or predicted model is produced.

Frozen input staging and ZIP creation are real. External processes are mocked
as failures, and every returned report explicitly remains incomplete.
"""
from __future__ import annotations

from contextlib import ExitStack, contextmanager, redirect_stderr, redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import run_matrix as runner


class TestMatrixRunFailures(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="COX_MATRIX_OFFLINE_TEST_")
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.system = "cox1-ibuprofen"
        self.source = "a" * 40
        self.silence = ExitStack()
        self.silence.enter_context(redirect_stdout(io.StringIO()))
        self.silence.enter_context(redirect_stderr(io.StringIO()))
        self.addCleanup(self.silence.close)

    def setup_receipt(self, case, **overrides):
        record = {"schema": "cox-matrix-setup", "profile": runner.matrix.PROFILE,
                  "system": case, "input_manifest_sha256": runner.matrix.MANIFEST_SHA256[case],
                  "status": "prepared_not_run", "test_fixture": "OFFLINE TEST ONLY"}
        record.update(overrides)
        runner.pilot.dump(self.work / ("setup-" + case + ".json"), record)

    @contextmanager
    def failed_external_execution(self, *, parser_fails=False):
        """Only process/download boundaries are mocked, never input staging."""
        def fake_extract(_archive, cache):
            runner.pilot.dump(cache / "molecules-inventory.json", {
                "test_fixture": "OFFLINE TEST ONLY; no cache or prediction was downloaded", "files": []})

        def checked(command, log, cwd=None):
            log.parent.mkdir(parents=True, exist_ok=True)
            log.write_text("OFFLINE TEST ONLY: external command was not executed.\n")
            if parser_fails and "_parser" in command:
                raise RuntimeError("OFFLINE TEST ONLY: simulated parser failure")
            return 0

        def failed_prediction(command, log, cwd=None):
            log.parent.mkdir(parents=True, exist_ok=True)
            log.write_text("OFFLINE TEST ONLY: simulated failed prediction; no model was created.\n")
            return 137

        def incomplete_validation(command, **_kwargs):
            self.assertEqual(Path(command[1]).name, "validate_matrix_run.py")
            system = command[command.index("--system") + 1]
            output = Path(command[command.index("--output") + 1])
            runner.pilot.dump(output, {
                "schema": "cox-matrix-return-validation", "schema_version": "0.5a", "system": system,
                "status": "technical_incomplete", "technical_success": False,
                "scientific_review": "pending", "result_ready": False, "app_import_ready": False,
                "issues": ["OFFLINE TEST ONLY: deliberately incomplete failure fixture; no inference"]})
            return subprocess.CompletedProcess(command, 1)

        with ExitStack() as stack:
            mocks = {}
            mocks["preflight"] = stack.enter_context(patch.object(runner, "preflight", return_value={"setup_ready": True}))
            mocks["download"] = stack.enter_context(patch.object(runner.pilot, "download_asset"))
            stack.enter_context(patch.object(runner.pilot, "extract_molecules", side_effect=fake_extract))
            mocks["checked"] = stack.enter_context(patch.object(runner.pilot, "checked_command", side_effect=checked))
            mocks["prediction"] = stack.enter_context(patch.object(runner.pilot, "logged_command", side_effect=failed_prediction))
            mocks["validation"] = stack.enter_context(patch.object(runner.subprocess, "run", side_effect=incomplete_validation))
            yield mocks

    def receipt(self, system):
        return runner.pilot.load(self.work / ("last-run-" + system + ".json"))

    def assert_incomplete_archive(self, receipt, system):
        self.assertEqual(receipt["system"], system)
        self.assertFalse(receipt["technical_success"])
        self.assertFalse(receipt["result_ready"])
        self.assertFalse(receipt["app_import_ready"])
        self.assertEqual(receipt["scientific_review"], "pending")
        self.assertEqual(receipt["pose_check_status"], "skipped")
        self.assertFalse(receipt["basic_pose_checks_passed"])
        info = receipt["archive"]
        self.assertTrue(info["created"])
        archive = Path(info["path"])
        self.assertTrue(archive.name.startswith("COX_Matrix_" + system + "_"))
        self.assertEqual(info["bytes"], archive.stat().st_size)
        self.assertEqual(info["sha256"], hashlib.sha256(archive.read_bytes()).hexdigest())
        with zipfile.ZipFile(archive) as bundle:
            names = set(bundle.namelist())
            self.assertIn("validation.json", names)
            self.assertIn("pose-check.json", names)
            self.assertNotIn("DO_NOT_REUSE.txt", names)
            self.assertFalse(any("predictions/" in name or name.endswith(".cif") for name in names))
            manifest = json.loads(bundle.read("run-manifest.json"))
            self.assertEqual(manifest["system"], system)
            self.assertEqual(manifest["phase"], "failed")
            self.assertFalse(manifest["technical_success"])
            package = json.loads(bundle.read("input-package/manifest.json"))
            self.assertEqual(package["system_id"], system)
            self.assertEqual(hashlib.sha256(bundle.read("input.yaml")).hexdigest(), package["input_sha256"])
            self.assertEqual(hashlib.sha256(bundle.read("msa/input_0.csv")).hexdigest(),
                             runner.matrix.verify(system)["msa"]["csv"]["sha256"])
            self.assertEqual(json.loads(bundle.read("validation.json"))["status"], "technical_incomplete")
            self.assertEqual(json.loads(bundle.read("pose-check.json"))["status"], "skipped")
        return archive, manifest

    def test_setup_without_gpu_never_installs_or_downloads(self):
        work = self.work / "not-created"
        with patch.object(runner.pilot.shutil, "which", return_value=None), \
                patch.object(runner.pilot, "setup") as setup, \
                patch.object(runner.pilot, "download_asset") as download:
            self.assertEqual(runner.setup(work, self.system), 2)
            setup.assert_not_called()
            download.assert_not_called()
        self.assertFalse(work.exists())

    def test_run_without_gpu_clears_only_its_stale_receipt(self):
        own = self.work / ("last-run-" + self.system + ".json")
        other = self.work / "last-run-cox2-celecoxib.json"
        own.write_text('{"old":true}')
        other.write_text('{"other":"keep"}')
        with patch.object(runner.pilot.shutil, "which", return_value=None), \
                patch.object(runner.pilot, "download_asset") as download, \
                patch.object(runner.pilot, "logged_command") as prediction:
            self.assertEqual(runner.run(self.work, self.source, self.system), 2)
            download.assert_not_called()
            prediction.assert_not_called()
        self.assertFalse(own.exists())
        self.assertEqual(other.read_text(), '{"other":"keep"}')
        self.assertFalse((self.work / "runs").exists())
        self.assertFalse((self.work / "returns").exists())

    def test_wrong_setup_or_nonfull_source_pin_stops_before_assets(self):
        for source, overrides in [("short-pin", {}), ("0" * 40, {}),
                                  (self.source, {"system": "cox2-celecoxib"})]:
            with self.subTest(source=source, overrides=overrides):
                self.setup_receipt(self.system, **overrides)
                with patch.object(runner, "preflight", return_value={"setup_ready": True}), \
                        patch.object(runner.pilot, "download_asset") as download:
                    with self.assertRaises(ValueError):
                        runner.run(self.work, source, self.system)
                    download.assert_not_called()
        self.assertFalse((self.work / "runs").exists())

    def test_each_failed_combination_returns_its_own_fresh_zip(self):
        old_run = self.work / "runs/old-unrelated-case"
        old_run.mkdir(parents=True)
        (old_run / "DO_NOT_REUSE.txt").write_text("OFFLINE TEST ONLY: previous unrelated result")
        old_zip = self.work / "returns/COX_Matrix_old_case.zip"
        old_zip.parent.mkdir()
        old_zip.write_bytes(b"OFFLINE TEST ONLY: previous archive marker")
        old_bytes = old_zip.read_bytes()
        archives = []
        for system in runner.matrix.SYSTEMS:
            with self.subTest(system=system):
                self.setup_receipt(system)
                runner.pilot.dump(self.work / ("last-run-" + system + ".json"), {"archive": str(old_zip)})
                with self.failed_external_execution() as calls:
                    self.assertEqual(runner.run(self.work, self.source, system), 2)
                    self.assertEqual(calls["prediction"].call_count, 1)
                    self.assertEqual(calls["validation"].call_count, 2)
                archive, manifest = self.assert_incomplete_archive(self.receipt(system), system)
                self.assertEqual(manifest["exit_code"], 137)
                archives.append(archive)
        self.assertEqual(len(set(archives)), 3)
        self.assertEqual(old_zip.read_bytes(), old_bytes)
        self.assertTrue((old_run / "DO_NOT_REUSE.txt").is_file())

    def test_repeated_case_keeps_prior_return_and_points_to_new_id(self):
        self.setup_receipt(self.system)
        archives, identifiers = [], []
        with self.failed_external_execution() as calls:
            for _ in range(2):
                self.assertEqual(runner.run(self.work, self.source, self.system), 2)
                archive, manifest = self.assert_incomplete_archive(self.receipt(self.system), self.system)
                archives.append(archive)
                identifiers.append(manifest["run_id"])
            self.assertEqual(calls["prediction"].call_count, 2)
        self.assertNotEqual(identifiers[0], identifiers[1])
        self.assertNotEqual(archives[0], archives[1])
        self.assertTrue(all(path.is_file() for path in archives))
        self.assertEqual(Path(self.receipt(self.system)["archive"]["path"]), archives[1])

    def test_parser_exception_still_returns_incomplete_evidence(self):
        self.setup_receipt(self.system)
        with self.failed_external_execution(parser_fails=True) as calls:
            self.assertEqual(runner.run(self.work, self.source, self.system), 2)
            calls["prediction"].assert_not_called()
        _, manifest = self.assert_incomplete_archive(self.receipt(self.system), self.system)
        self.assertIsNone(manifest["exit_code"])
        self.assertIn("simulated parser failure", manifest["error"])


if __name__ == "__main__":
    unittest.main()
