"""CPU-only execution checks for the guided notebook; no Boltz/GPU run."""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import tempfile
from unittest.mock import patch

import test_colab_bootstrap as base


class GuidedColabTests(base.ColabBootstrapTests):
    def setUp(self):
        self.previous_notebook = base.NOTEBOOK
        base.NOTEBOOK = base.ROOT / "notebooks/COX_LAB_Boltz2_Folgelauf_V0.4c.ipynb"
        self.temporary = tempfile.TemporaryDirectory()
        self.work = Path(self.temporary.name)

    def tearDown(self):
        base.NOTEBOOK = self.previous_notebook
        self.temporary.cleanup()

    def namespace(self):
        return {"WORK": self.work, "PROFILE": "guided-v04c", "Path": Path,
                "PY312": Path("/python312"), "RUNNER": Path("/runner.py"),
                "RUN_ENV": {}, "COX_COMMIT": "b" * 40}

    def test_setup_and_run_reach_only_the_declared_followup_profile(self):
        calls = []
        ns = self.namespace()
        ns.update(SOURCE_READY=True, run_live=lambda argv, **kw: calls.append(argv) or 0)
        with contextlib.redirect_stdout(io.StringIO()):
            exec(base.cells()[3], ns)
            exec(base.cells()[4], ns)
        self.assertEqual(len(calls), 2)
        for argv, action in zip(calls, ("setup", "run")):
            self.assertEqual(argv[2], action)
            self.assertEqual(argv[argv.index("--profile") + 1], "guided-v04c")
            self.assertEqual(argv[argv.index("--workdir") + 1], self.work)
        self.assertEqual(calls[1][calls[1].index("--source-commit") + 1], "b" * 40)

    def test_repeat_run_click_does_not_start_a_second_process(self):
        calls = []
        ns = self.namespace()
        ns.update(SETUP_READY=True, FOLLOWUP_RUN_ATTEMPTED=False,
                  run_live=lambda argv, **kw: calls.append(argv) or 0)
        with contextlib.redirect_stdout(io.StringIO()):
            exec(base.cells()[4], ns)
            with self.assertRaisesRegex(RuntimeError, "bereits ein Versuch"):
                exec(base.cells()[4], ns)
        self.assertEqual(len(calls), 1)

    def test_repeating_setup_does_not_clear_an_existing_attempt(self):
        calls = []
        ns = self.namespace()
        ns.update(SOURCE_READY=True, FOLLOWUP_RUN_ATTEMPTED=True,
                  run_live=lambda argv, **kw: calls.append(argv) or 0)
        with contextlib.redirect_stdout(io.StringIO()):
            exec(base.cells()[3], ns)
            with self.assertRaisesRegex(RuntimeError, "bereits ein Versuch"):
                exec(base.cells()[4], ns)
        self.assertEqual([argv[2] for argv in calls], ["setup"])

    def test_download_rejects_an_old_baseline_pointer(self):
        (self.work / "last-run.json").write_text(json.dumps({
            "profile": "baseline-v04a", "archive": {"created": False}}))
        ns = self.namespace()
        ns["FOLLOWUP_RUN_ATTEMPTED"] = True
        with self.assertRaisesRegex(RuntimeError, "nicht zum Folgeprofil"):
            exec(base.cells()[5], ns)

    def test_download_rejects_a_modified_archive(self):
        returns = self.work / "returns"
        returns.mkdir()
        archive = returns / "run.zip"
        archive.write_bytes(b"changed")
        (self.work / "last-run.json").write_text(json.dumps({
            "profile": "guided-v04c", "archive": {
                "created": True, "path": str(archive), "bytes": 7,
                "sha256": hashlib.sha256(b"correct").hexdigest()}}))
        ns = self.namespace()
        ns["FOLLOWUP_RUN_ATTEMPTED"] = True
        with contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(RuntimeError, "Prüfsumme"):
                exec(base.cells()[5], ns)

    def test_diagnostic_status_is_available_when_no_archive_exists(self):
        status = self.work / "last-run.json"
        status.write_text(json.dumps({"profile": "guided-v04c",
                                     "archive": {"created": False}}))
        ns = self.namespace()
        ns["FOLLOWUP_RUN_ATTEMPTED"] = True
        out = io.StringIO()
        # This test runs outside Colab: the fallback must point to this status.
        with patch.dict("sys.modules", {"google.colab": None}), contextlib.redirect_stdout(out):
            exec(base.cells()[5], ns)
        self.assertIn(str(status), out.getvalue())


if __name__ == "__main__":
    import unittest
    unittest.main()
