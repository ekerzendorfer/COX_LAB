"""Offline profile/evidence tests; no guided GPU prediction is claimed."""
from __future__ import annotations

import copy
import gzip
import json
from pathlib import Path
import shutil
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from test_pilot_run import refresh, runner, synthetic_fixture, validator, write


GUIDED = "guided-v04c"


def synthetic_guided_fixture(run):
    """Synthetic format fixture with real frozen CSV but deliberately fake MSA arrays."""
    synthetic_fixture(run)
    shutil.rmtree(run / "input-package")
    runner.profiles.stage_inputs(run, GUIDED)
    spec = runner.profiles.specification(GUIDED)
    frozen = runner.load(spec["package"] / "profile.json")
    manifest = runner.load(run / "run-manifest.json")
    manifest.update(schema_version="0.4c", profile=GUIDED, input_sha256=spec["input_sha256"],
                    app_import_ready=False, baseline_run_id=frozen["baseline_run_id"],
                    baseline_input_sha256=frozen["baseline_input_sha256"],
                    profile_sha256=runner.profiles.GUIDED_PROFILE_SHA256,
                    effective_parameters=runner.load(spec["package"] / "run-plan.json")["parameters"],
                    command_argv=runner.command_argv("/TEST_ONLY/bin/boltz", Path("/TEST_ONLY/cache"), GUIDED))
    runner.dump(run / "run-manifest.json", manifest)
    parser = runner.load(run / "parser-check.json")
    parser["input_sha256"] = spec["input_sha256"]
    runner.dump(run / "parser-check.json", parser)
    runtime = runner.load(run / "runtime.json")
    runtime["source_hashes"] = runner.profiles.expected_sources(runner.SOURCE_HASHES, GUIDED)
    runner.dump(run / "runtime.json", runtime)
    # Local-MSA processing never creates a new server response or output CSV.
    shutil.rmtree(run / validator.RESULT / "msa")
    path = run / validator.RESULT / "processed/msa/input_0.npz"
    np.savez_compressed(path, sequences=np.zeros(2), residues=np.zeros(1102),
                        deletions=np.zeros(0, dtype=[("res_idx", "i2"), ("deletion", "i2")]))
    refresh(run)


class TestGuidedPilotProfile(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def test_guided_input_changes_only_the_msa_path(self):
        spec = runner.profiles.verify(GUIDED)
        original = runner.load(runner.PACKAGE / "input.yaml")
        guided = runner.load(spec["package"] / "input.yaml")
        self.assertEqual(guided["sequences"][0]["protein"].pop("msa"), "msa/input_0.csv")
        self.assertEqual(guided, original)
        self.assertNotIn("templates", guided)
        self.assertNotIn("constraints", guided)

    def test_guided_uses_potentials_one_model_and_official_parallel_default(self):
        original = runner.command_argv("boltz", self.root / "cache")
        guided = runner.command_argv("boltz", self.root / "cache", GUIDED)
        expected = list(original)
        for flag, size in (("--max_parallel_samples", 2), ("--use_msa_server", 1),
                           ("--msa_server_url", 2), ("--msa_pairing_strategy", 2)):
            i = expected.index(flag)
            del expected[i:i + size]
        expected.insert(expected.index("--cache"), "--use_potentials")
        self.assertEqual(guided, expected)
        self.assertEqual(guided[guided.index("--diffusion_samples") + 1], "1")
        plan = runner.load(runner.profiles.GUIDED_PACKAGE / "run-plan.json")
        self.assertEqual(plan["parameters"]["max_parallel_samples"], 5)
        self.assertEqual(plan["followup_scope"]["automatic_retries"], 0)
        self.assertFalse(plan["memory_profile"]["guaranteed_t4_fit"])

    def test_staged_csv_is_the_first_run_and_gzip_is_deterministic(self):
        run = self.root / "run"
        run.mkdir()
        runner.profiles.stage_inputs(run, GUIDED)
        expected = runner.load(runner.profiles.GUIDED_PACKAGE / "baseline-msa.json")["csv"]
        csv = run / expected["path"]
        self.assertEqual(csv.stat().st_size, 8308810)
        self.assertEqual(runner.sha256(csv), expected["sha256"])
        compressed = runner.profiles.GUIDED_PACKAGE / "msa/input_0.csv.gz"
        header = compressed.read_bytes()[:10]
        self.assertEqual(header[4:8], b"\x00\x00\x00\x00")  # frozen mtime
        self.assertEqual(header[3] & 8, 0)  # no host-dependent filename
        self.assertEqual(gzip.decompress(compressed.read_bytes()), csv.read_bytes())
        self.assertTrue((run / "baseline-input-package/input.yaml").is_file())
        self.assertFalse((run / "run").exists())  # no old predictions staged

    def test_profile_verification_precedes_environment_or_gpu_actions(self):
        with patch.object(runner.profiles, "verify", side_effect=ValueError("changed profile")), \
                patch.object(runner.shutil, "which") as gpu, patch.object(runner, "download_asset") as download:
            with self.assertRaisesRegex(ValueError, "changed profile"):
                runner.setup(self.root, GUIDED)
        gpu.assert_not_called()
        download.assert_not_called()

    def test_unknown_profile_is_never_an_alias_for_baseline(self):
        with self.assertRaisesRegex(ValueError, "Unknown pilot profile"):
            runner.command_argv("boltz", self.root, "unknown")
        report = validator.validate(self.root, "unknown")
        self.assertEqual(report["status"], "evidence_invalid")

    def test_profiles_cannot_accept_each_others_manifests(self):
        baseline = self.root / "baseline"
        synthetic_fixture(baseline)
        self.assertEqual(validator.validate(baseline, GUIDED)["status"], "evidence_invalid")
        guided = self.root / "guided"
        synthetic_guided_fixture(guided)
        self.assertEqual(validator.validate(guided)["status"], "evidence_invalid")

    def test_local_csv_does_not_require_new_server_artifacts_but_fake_arrays_fail(self):
        run = self.root / "run"
        synthetic_guided_fixture(run)
        self.assertFalse((run / validator.RESULT / "msa").exists())
        result = validator.validate(run, GUIDED)
        self.assertEqual(result["status"], "evidence_invalid")
        self.assertIn("Processed guided MSA arrays differ", result["issues"][0])
        self.assertFalse(result["app_import_ready"])

    def test_changed_csv_rejected_after_inventory_refresh(self):
        run = self.root / "run"
        synthetic_guided_fixture(run)
        csv = run / "msa/input_0.csv"
        with csv.open("a") as stream:
            stream.write("\n")
        refresh(run)
        result = validator.validate(run, GUIDED)
        self.assertIn("MSA differs from the archived", result["issues"][0])

    def test_guided_requires_deletions_and_never_unpickles_them(self):
        for mode in ("missing", "object"):
            with self.subTest(mode=mode):
                run = self.root / mode
                synthetic_guided_fixture(run)
                path = run / validator.RESULT / "processed/msa/input_0.npz"
                arrays = {"sequences": np.zeros(2), "residues": np.zeros(1102)}
                if mode == "object":
                    arrays["deletions"] = np.array(None, dtype=object)
                np.savez_compressed(path, **arrays)
                refresh(run)
                result = validator.validate(run, GUIDED)
                self.assertEqual(result["status"], "evidence_invalid")
                self.assertIn("deletions" if mode == "missing" else "allow_pickle=False", result["issues"][0])

    def test_extra_physics_source_identity_is_required(self):
        run = self.root / "run"
        synthetic_guided_fixture(run)
        runtime = runner.load(run / "runtime.json")
        runtime["source_hashes"] = runner.SOURCE_HASHES
        runner.dump(run / "runtime.json", runtime)
        refresh(run)
        self.assertIn("runtime code identity", validator.validate(run, GUIDED)["issues"][0])

    def test_msa_signature_preserves_shape_dtype_and_content(self):
        original = np.array([(1, -1), (2, -1)], dtype=[("index", "i2"), ("tax", "i4")])
        signature = runner.profiles.array_signature(original)
        for changed in (original.reshape(1, 2), original.astype([("index", "i4"), ("tax", "i4")]), original[::-1]):
            self.assertNotEqual(signature, runner.profiles.array_signature(changed))
        with self.assertRaisesRegex(ValueError, "Object arrays"):
            runner.profiles.array_signature(np.array(None, dtype=object))

    def finalize_fixture(self, status, *, corrupt_source=False, technical=False):
        run = self.root / "run"
        write(run / "source.txt", "TEST ONLY original inference evidence\n")
        record = {"phase": "finished", "scientific_review": "pending", "result_ready": False, "app_import_ready": False}
        seen_inventories = []

        def fake_validator(argv, **kwargs):
            # Test the integration's file binding, not a synthetic scientific result.
            manifest = runner.load(run / "run-manifest.json")
            seen_inventories.append(copy.deepcopy(manifest["files"]))
            hashes_match = all((run / f["path"]).is_file() and runner.sha256(run / f["path"]) == f["sha256"] for f in manifest["files"])
            complete = technical and hashes_match
            runner.dump(run / "validation.json", {"technical_success": complete, "result_ready": False, "app_import_ready": False})
            return SimpleNamespace(returncode=0 if complete else 1)

        def fake_pose(argv, log, **kwargs):
            write(log, "TEST ONLY pose screen log\n")
            if corrupt_source:
                write(run / "source.txt", "TEST ONLY changed by a faulty checker\n")
            runner.dump(run / "pose-check.json", {"schema": "cox-pilot-pose-check", "status": status,
                        "basic_pose_checks_passed": status == "passed", "result_ready": False, "app_import_ready": False})
            return {"passed": 0, "blocked": 2, "error": 1}[status]

        with patch.object(runner.subprocess, "run", side_effect=fake_validator), \
                patch.object(runner, "logged_command", side_effect=fake_pose) as pose_call:
            details = runner.finalize_evidence(run, record, Path("/TEST_ONLY/python"), GUIDED)
        return run, record, details, seen_inventories, pose_call

    def test_stereo_block_is_separate_from_technical_success_and_report_is_hashed(self):
        run, record, details, inventories, pose_call = self.finalize_fixture("blocked", technical=True)
        self.assertTrue(record["technical_success"])
        self.assertEqual(details["pose_check_status"], "blocked")
        self.assertEqual(details["pose_checker_exit_code"], 2)
        self.assertFalse(details["basic_pose_checks_passed"])
        self.assertFalse(record["result_ready"])
        self.assertFalse(record["app_import_ready"])
        self.assertEqual(pose_call.call_count, 1)
        self.assertEqual(len(inventories), 2)
        names = {f["path"] for f in inventories[-1]}
        self.assertEqual(names, {"source.txt", "pose-check.json", "logs/pose-check.log"})
        self.assertNotIn("validation.json", names)
        self.assertNotIn("run-manifest.json", names)

    def test_passed_basic_screen_never_grants_import_approval(self):
        _, record, details, _, _ = self.finalize_fixture("passed", technical=True)
        self.assertTrue(record["technical_success"])
        self.assertTrue(details["basic_pose_checks_passed"])
        self.assertEqual(record["scientific_review"], "pending")
        self.assertFalse(record["result_ready"])
        self.assertFalse(record["app_import_ready"])

    def test_screen_never_runs_on_incomplete_technical_evidence(self):
        _, record, details, inventories, pose_call = self.finalize_fixture("passed", technical=False)
        pose_call.assert_not_called()
        self.assertFalse(record["technical_success"])
        self.assertEqual(details["pose_check_status"], "skipped")
        self.assertIn("pose-check.json", {f["path"] for f in inventories[-1]})

    def test_screen_cannot_silently_change_original_inference_hashes(self):
        _, record, _, inventories, _ = self.finalize_fixture("passed", corrupt_source=True, technical=True)
        self.assertFalse(record["technical_success"])
        original = next(f for f in inventories[0] if f["path"] == "source.txt")
        final = next(f for f in inventories[-1] if f["path"] == "source.txt")
        self.assertEqual(original, final)


if __name__ == "__main__":
    unittest.main()
