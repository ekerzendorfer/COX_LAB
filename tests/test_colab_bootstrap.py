"""CPU-only checks of notebook startup and subprocess handling; no Boltz run."""
import ast
import contextlib
import io
import json
import os
from pathlib import Path
import queue
import signal
import subprocess
import sys
import threading
import time
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / "notebooks/COX_LAB_Boltz2_Pilot_V0.4b.1.ipynb"


def cells():
    return ["".join(c["source"]) for c in json.loads(NOTEBOOK.read_text())["cells"]
            if c["cell_type"] == "code"]


def live_function():
    tree = ast.parse(cells()[1])
    function = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "run_live")
    ns = {"os": os, "queue": queue, "signal": signal, "subprocess": subprocess,
          "threading": threading, "time": time}
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(NOTEBOOK), "exec"), ns)
    return ns["run_live"]


class ColabBootstrapTests(unittest.TestCase):
    def test_cells_parse_without_saved_execution(self):
        nb = json.loads(NOTEBOOK.read_text())
        for cell in nb["cells"]:
            if cell["cell_type"] == "code":
                ast.parse("".join(cell["source"]))
                self.assertIsNone(cell["execution_count"])
                self.assertEqual(cell["outputs"], [])

    def test_missing_gpu_prints_immediately_and_stops_before_install(self):
        output = io.StringIO()
        namespace = {}
        with patch("sys.platform", "linux"), patch("platform.machine", return_value="x86_64"), \
             patch("shutil.which", return_value=None), contextlib.redirect_stdout(output):
            with self.assertRaisesRegex(RuntimeError, "GPU-Werkzeuge fehlen"):
                exec(cells()[0], namespace)
        self.assertTrue(output.getvalue().startswith("Startprüfung läuft"))
        self.assertFalse(namespace["RUNTIME_READY"])
        self.assertFalse(namespace["BOOTSTRAP_READY"])

    def test_gpu_timeout_is_bounded_and_explained(self):
        output = io.StringIO()
        with patch("sys.platform", "linux"), patch("platform.machine", return_value="x86_64"), \
             patch("shutil.which", return_value="/test/nvidia-smi"), \
             patch("subprocess.run", side_effect=subprocess.TimeoutExpired("nvidia-smi", 20)), \
             contextlib.redirect_stdout(output):
            with self.assertRaisesRegex(RuntimeError, "20 Sekunden"):
                exec(cells()[0], {})
        self.assertIn("Startprüfung läuft", output.getvalue())

    def test_out_of_order_cells_stop_before_any_side_effect(self):
        for source in cells()[1:]:
            with self.subTest(first_line=source.splitlines()[0]):
                with patch("subprocess.Popen") as popen, patch("urllib.request.urlopen") as urlopen:
                    with self.assertRaises(RuntimeError):
                        exec(source, {})
                    popen.assert_not_called()
                    urlopen.assert_not_called()

    def test_subprocess_output_and_failure_reach_notebook(self):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            result = live_function()([sys.executable, "-c", "print('visible child output'); raise SystemExit(7)"],
                                     env=os.environ.copy(), label="test child", check=False, timeout=5)
        self.assertEqual(result, 7)
        self.assertIn("visible child output", output.getvalue())

    def test_quiet_subprocess_can_be_timed_out(self):
        started = time.monotonic()
        with contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(TimeoutError):
                live_function()([sys.executable, "-c", "import time; time.sleep(30)"],
                                env=os.environ.copy(), label="quiet child", timeout=0.1)
        self.assertLess(time.monotonic() - started, 5)


if __name__ == "__main__":
    unittest.main()
