"""Exercise supervisor failure, false-success, duplicate-run and signal behavior."""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
import unittest


SUPERVISOR = Path(__file__).with_name("supervise_ccsn_saha.py").resolve()


class SupervisorTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        (self.root / "manifest.json").write_text(json.dumps({
            "target_physical_seconds": 10000, "time_unit_seconds": 1,
            "expected_active_cells": 1}))
        (self.root / "parameters.txt").write_text("")
        self.process = None

    def tearDown(self):
        if self.process is not None and self.process.poll() is None:
            self.process.terminate()
            try:
                self.process.wait(timeout=15)
            except subprocess.TimeoutExpired:
                self.process.kill()
                self.process.wait()
        self.temporary.cleanup()

    def solver(self, source):
        executable = self.root / "flare"
        executable.write_text(f"#!{sys.executable}\n" + source)
        executable.chmod(0o700)

    def invoke(self):
        return subprocess.run([sys.executable, str(SUPERVISOR), str(self.root)],
                              capture_output=True, text=True, timeout=20)

    def test_solver_failure_is_reported(self):
        self.solver("raise SystemExit(7)\n")
        result = self.invoke()
        self.assertNotEqual(result.returncode, 0)
        progress = json.loads((self.root / "progress.json").read_text())
        self.assertEqual(progress["status"], "failed")
        self.assertEqual(progress["exit_code"], 7)

    def test_zero_exit_without_target_is_not_completion(self):
        self.solver("raise SystemExit(0)\n")
        self.assertNotEqual(self.invoke().returncode, 0)
        self.assertEqual(json.loads((self.root / "progress.json").read_text())["status"],
                         "verification_failed")

    def test_existing_run_is_not_overwritten(self):
        self.solver("raise SystemExit(0)\n")
        old = '{"status":"running","solver_pid":123}\n'
        (self.root / "progress.json").write_text(old)
        self.assertNotEqual(self.invoke().returncode, 0)
        self.assertEqual((self.root / "progress.json").read_text(), old)

    def test_stop_reaps_actual_solver(self):
        self.solver("import time\nprint('ready', flush=True)\ntime.sleep(120)\n")
        self.process = subprocess.Popen([sys.executable, str(SUPERVISOR), str(self.root)],
                                        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        deadline = time.monotonic() + 15
        progress = {}
        while time.monotonic() < deadline:
            path = self.root / "progress.json"
            if path.exists():
                progress = json.loads(path.read_text())
                if progress.get("solver_pid"):
                    break
            time.sleep(0.05)
        self.assertIn("solver_pid", progress)
        pid = progress["solver_pid"]
        os.kill(self.process.pid, signal.SIGTERM)
        self.process.wait(timeout=20)
        final = json.loads((self.root / "progress.json").read_text())
        self.assertEqual(final["status"], "stopped")
        self.assertEqual(final["exit_code"], -signal.SIGTERM)
        with self.assertRaises(ProcessLookupError):
            os.kill(pid, 0)


if __name__ == "__main__":
    unittest.main()
