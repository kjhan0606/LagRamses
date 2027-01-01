"""Reproduce the saved log sample and reject mismatches in multi-line Fortran records."""
import json
from pathlib import Path
import re
import sys
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import replay


class Comparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = Path("/gpfs/kjhan/RAR_QUMOND/runs")
        cls.state = json.loads((HERE/"pair.json").read_text())
        cls.base = json.loads((replay.PREVIOUS/"inventory.json").read_text())
        cls.text, _ = replay.read_ranks(cls.root/"g451_l12_epoch_q_1914122", cls.state["q"]["prefixes"])

    def test_both_models(self):
        self.assertEqual(replay.matched(self.root, self.state), self.state)

    def test_partial_final_step(self):
        self.assertEqual(replay.qumond(self.text+"\n RAR_GLOBAL_INVENTORY_V1after_native_birth 13",
                                       self.base)["completed"], self.state["q"]["completed"])

    def reject(self, pattern, replacement):
        text, count = re.subn(pattern, replacement, self.text, count=1)
        self.assertEqual(count, 1)
        self.assertNotEqual(text, self.text)
        with self.assertRaises((AssertionError, ValueError)):
            replay.qumond(text, self.base)

    def test_solver_residual(self):
        self.reject(r"(RAR_QUMOND_PUBLICATION_V1(?:\s+\S+){5}\s+)\S+", r"\g<1>1.1e-9")

    def test_wrong_cooling_epoch(self):
        self.reject(r"(RAR_GLOBAL_INVENTORY_V2before_cooling\s+0\s+)\S+", r"\g<1>-71.")

    def test_missing_level(self):
        self.reject(r"RAR_GLOBAL_INVENTORY_V2after_cooling", "removed")

    def test_tracer_slot(self):
        self.reject(r"(RAR_GLOBAL_INVENTORY_V1after_native_birth\s+0\s+\S+\s+)19\s",
                    r"\g<1>18 ")


if __name__ == "__main__":
    unittest.main()
