"""CPU-only checks of the three matrix notebook contracts and run guards."""
import ast
import contextlib
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_matrix_notebooks as builder


class MatrixNotebookTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.work = Path(self.temporary.name)

    def tearDown(self):
        self.temporary.cleanup()

    def cells(self, system, commit="b" * 40):
        return ["".join(c["source"]) for c in builder.build_notebook(system, commit)["cells"]
                if c["cell_type"] == "code"]

    def namespace(self, system):
        return {"WORK": self.work, "SYSTEM": system, "PROFILE": "matrix-guided-v05a", "Path": Path,
                "PY312": Path("/python312"), "RUNNER": Path("/runner.py"),
                "RUN_ENV": {}, "COX_COMMIT": "b" * 40}

    def test_published_files_have_one_real_source_pin_and_no_saved_execution(self):
        commits = set()
        for system, spec in builder.SYSTEMS.items():
            with self.subTest(system=system):
                path = ROOT / "notebooks" / spec["file"]
                notebook = json.loads(path.read_text())
                text = "".join(notebook["cells"][2]["source"])
                match = re.search(r'^COX_COMMIT = "([0-9a-f]{40})"$', text, flags=re.MULTILINE)
                self.assertIsNotNone(match, "Notebook must be pinned before publication")
                self.assertNotEqual(match.group(1), "0" * 40)
                commits.add(match.group(1))
                self.assertEqual(notebook, builder.build_notebook(system, match.group(1)))
                self.assertEqual(len({cell["id"] for cell in notebook["cells"]}), len(notebook["cells"]))
                for cell in notebook["cells"]:
                    self.assertRegex(cell["id"], r"^[a-zA-Z0-9_-]{1,64}$")
                    if cell["cell_type"] == "code":
                        ast.parse("".join(cell["source"]))
                        self.assertEqual(cell["outputs"], [])
                        self.assertIsNone(cell["execution_count"])
        self.assertEqual(len(commits), 1)

    def test_unpinned_preparation_stops_before_gpu_lookup_or_download(self):
        for system in builder.SYSTEMS:
            with self.subTest(system=system), patch("shutil.which") as which, \
                 patch("urllib.request.urlopen") as urlopen, contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(RuntimeError, "keinen gültigen festen Quellstand"):
                    exec(self.cells(system, builder.UNPINNED)[0], {})
                which.assert_not_called()
                urlopen.assert_not_called()

    def test_missing_gpu_and_timeout_stop_before_download(self):
        for system in builder.SYSTEMS:
            with self.subTest(system=system), patch("sys.platform", "linux"), \
                 patch("platform.machine", return_value="x86_64"), \
                 patch("shutil.which", return_value=None), patch("urllib.request.urlopen") as urlopen, \
                 contextlib.redirect_stdout(io.StringIO()) as out:
                ns = {}
                with self.assertRaisesRegex(RuntimeError, "GPU-Werkzeuge fehlen"):
                    exec(self.cells(system)[0], ns)
                self.assertTrue(out.getvalue().startswith("Startprüfung läuft"))
                self.assertFalse(ns["RUNTIME_READY"])
                urlopen.assert_not_called()
            with self.subTest(timeout_system=system), patch("sys.platform", "linux"), \
                 patch("platform.machine", return_value="x86_64"), \
                 patch("shutil.which", return_value="/test/nvidia-smi"), \
                 patch("subprocess.run", side_effect=subprocess.TimeoutExpired("nvidia-smi", 20)), \
                 contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(RuntimeError, "20 Sekunden"):
                    exec(self.cells(system)[0], {})

    def test_out_of_order_cells_have_no_subprocess_or_download_side_effect(self):
        for system in builder.SYSTEMS:
            for source in self.cells(system)[1:]:
                with self.subTest(system=system,first_line=source.splitlines()[0]), \
                     patch("subprocess.Popen") as popen, patch("urllib.request.urlopen") as urlopen:
                    with self.assertRaises(RuntimeError):
                        exec(source, {})
                    popen.assert_not_called()
                    urlopen.assert_not_called()

    def test_setup_and_run_reach_only_the_declared_system_and_pinned_source(self):
        for system in builder.SYSTEMS:
            calls = []
            ns = self.namespace(system)
            ns.update(SOURCE_READY=True, run_live=lambda argv, **kw: calls.append(argv) or 0)
            with self.subTest(system=system), contextlib.redirect_stdout(io.StringIO()):
                exec(self.cells(system)[3], ns)
                exec(self.cells(system)[4], ns)
                self.assertEqual([argv[2] for argv in calls], ["setup", "run"])
                for argv in calls:
                    self.assertEqual(argv[argv.index("--system") + 1], system)
                    self.assertEqual(argv[argv.index("--workdir") + 1], self.work)
                    self.assertNotIn("--profile", argv)
                self.assertEqual(calls[1][calls[1].index("--source-commit") + 1], "b" * 40)

    def test_repeat_run_or_repeated_setup_does_not_repeat_prediction(self):
        for system in builder.SYSTEMS:
            calls = []
            ns = self.namespace(system)
            ns.update(SOURCE_READY=True, SETUP_READY=True,
                      run_live=lambda argv, **kw: calls.append(argv) or 0)
            with self.subTest(system=system), contextlib.redirect_stdout(io.StringIO()):
                exec(self.cells(system)[4], ns)
                with self.assertRaisesRegex(RuntimeError, "bereits ein Versuch"):
                    exec(self.cells(system)[4], ns)
                exec(self.cells(system)[3], ns)
                with self.assertRaisesRegex(RuntimeError, "bereits ein Versuch"):
                    exec(self.cells(system)[4], ns)
                self.assertEqual([argv[2] for argv in calls], ["run", "setup"])

    def test_attempts_are_scoped_to_system_across_startup_and_setup(self):
        first, second = "cox2-celecoxib", "cox1-ibuprofen"
        calls = []
        ns = self.namespace(first)
        ns["run_live"] = lambda argv, **kw: calls.append(argv) or 0

        def select(system):
            with patch("sys.platform", "linux"), patch("platform.machine", return_value="x86_64"), \
                 patch("shutil.which", return_value="/test/nvidia-smi"), \
                 patch("subprocess.run", return_value=subprocess.CompletedProcess([], 0, stdout="0, TEST GPU, 15000 MiB, TEST DRIVER\n", stderr="")):
                exec(self.cells(system)[0], ns)
            ns["WORK"] = self.work
            ns["SOURCE_READY"] = True
            exec(self.cells(system)[3], ns)

        with contextlib.redirect_stdout(io.StringIO()):
            select(first)
            exec(self.cells(first)[4], ns)
            select(second)
            # A prior attempt for A must not permit an old B download.
            with self.assertRaisesRegex(RuntimeError, "noch kein Versuch"):
                exec(self.cells(second)[5], ns)
            exec(self.cells(second)[4], ns)
            select(first)
            with self.assertRaisesRegex(RuntimeError, "bereits ein Versuch"):
                exec(self.cells(first)[4], ns)
        self.assertEqual(ns["MATRIX_RUN_ATTEMPTS"], {first: True, second: True})
        self.assertEqual([argv[argv.index("--system") + 1] for argv in calls if argv[2] == "run"],
                         [first, second])

    def test_failed_launch_still_requires_explicit_new_notebook_invocation(self):
        for system in builder.SYSTEMS:
            ns = self.namespace(system)
            calls = []
            def failing_runner(argv, **kwargs):
                calls.append(argv)
                raise RuntimeError("synthetic interruption")
            ns.update(SETUP_READY=True, run_live=failing_runner)
            with self.subTest(system=system):
                with self.assertRaisesRegex(RuntimeError, "synthetic interruption"):
                    exec(self.cells(system)[4], ns)
                with self.assertRaisesRegex(RuntimeError, "bereits ein Versuch"):
                    exec(self.cells(system)[4], ns)
                self.assertEqual(len(calls), 1)

    def test_old_own_receipt_is_cleared_and_other_system_receipt_retained(self):
        system = "cox1-ibuprofen"
        own = self.work / f"last-run-{system}.json"
        other = self.work / "last-run-cox2-celecoxib.json"
        own.write_text("old")
        other.write_text("other")
        ns = self.namespace(system)
        ns.update(SETUP_READY=True, run_live=lambda argv, **kw: 1)
        with contextlib.redirect_stdout(io.StringIO()):
            exec(self.cells(system)[4], ns)
        self.assertFalse(own.exists())
        self.assertEqual(other.read_text(), "other")

    def test_download_rejects_another_combination(self):
        system = "cox1-celecoxib"
        (self.work / f"last-run-{system}.json").write_text(json.dumps({
            "system": "cox2-celecoxib", "archive": {"created": False}}))
        ns = self.namespace(system)
        ns["MATRIX_RUN_ATTEMPTS"] = {system: True}
        with self.assertRaisesRegex(RuntimeError, "nicht zu dieser Kombination"):
            exec(self.cells(system)[5], ns)

    def test_download_rejects_modified_and_outside_archives(self):
        system = "cox1-ibuprofen"
        (self.work / "returns").mkdir()
        archive = self.work / "returns" / "new.zip"
        archive.write_bytes(b"changed")
        receipt = self.work / f"last-run-{system}.json"
        ns = self.namespace(system)
        ns["MATRIX_RUN_ATTEMPTS"] = {system: True}
        for candidate, message in [(archive, "Prüfsumme"), (self.work / "outside.zip", "Rückgabeordner")]:
            receipt.write_text(json.dumps({"system":system, "archive":{
                "created":True, "path":str(candidate), "bytes":7,
                "sha256":hashlib.sha256(b"correct").hexdigest()}}))
            with self.subTest(path=candidate), contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(RuntimeError, message):
                    exec(self.cells(system)[5], ns)

    def test_own_diagnostic_status_is_available_when_no_archive_exists(self):
        for system in builder.SYSTEMS:
            status = self.work / f"last-run-{system}.json"
            status.write_text(json.dumps({"system":system, "archive":{"created":False}}))
            ns = self.namespace(system)
            ns["MATRIX_RUN_ATTEMPTS"] = {system: True}
            with self.subTest(system=system), patch.dict("sys.modules", {"google.colab":None}), \
                 contextlib.redirect_stdout(io.StringIO()) as out:
                exec(self.cells(system)[5], ns)
                self.assertIn(str(status), out.getvalue())

    def test_proven_process_streamer_is_unchanged(self):
        original = json.loads(builder.TEMPLATE.read_text())
        original_tree = ast.parse("".join(original["cells"][4]["source"]))
        original_function = next(n for n in original_tree.body if isinstance(n, ast.FunctionDef) and n.name == "run_live")
        for system in builder.SYSTEMS:
            tree = ast.parse(self.cells(system)[1])
            function = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "run_live")
            self.assertEqual(ast.dump(original_function), ast.dump(function))


if __name__ == "__main__":
    unittest.main()
