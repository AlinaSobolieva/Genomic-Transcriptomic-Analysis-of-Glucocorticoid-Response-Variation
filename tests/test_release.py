"""Lightweight smoke tests for reported published tables."""
import importlib.util
import unittest
from pathlib import Path

class TestRelease(unittest.TestCase):
    def test_frozen_tables(self):
        script = Path(__file__).resolve().parents[1] / "scripts/validation/verify_release.py"
        spec = importlib.util.spec_from_file_location("verify_release", script)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        checks = mod.verify()
        self.assertGreaterEqual(len(checks), 25)
        self.assertTrue(all(x["status"] == "PASS" for x in checks))

if __name__ == "__main__":
    unittest.main()
