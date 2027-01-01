"""Check the frozen restart across both the first L13 step and its growth."""
import json
import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare as c


class CheckRefinement(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.saved = json.loads((c.HERE/"report.json").read_text())
        log, _ = c.log_prefix(c.RUNS/"g451_z39_l_1913267", cls.saved["lcdm_prefixes"])
        cls.text = log[:list(c.CLOCK.finditer(log))[-1].end()]
        cls.parent = json.loads((c.RUNS/"g451_step621_l_1804836/summary.json").read_text())

    def test_replay(self):
        self.assertEqual(c.compare(self.saved["lcdm_prefixes"]), self.saved)
        self.assertEqual([x["step"] for x in self.saved["qumond_bracket"]], [666,667])
        fine = self.saved["lcdm_cooling"]["above_initial_level"]
        self.assertEqual((fine[0]["step"],fine[0]["leaves"],fine[-1]["leaves"]), (840,216,288))

    def reject(self, before, after):
        self.assertIn(before,self.text)
        with self.assertRaises(AssertionError):
            c.cooling(self.text.replace(before,after,1), self.parent)

    def test_missing_level(self):
        self.reject("[RAR_COOLING_LEVEL] level=13 step=840", "unreported")

    def test_new_level_clock(self):
        self.reject("seconds= 2.2765410432664507E+012", "seconds= 2.1765410432664507E+012")

    def test_wrong_cell_sign(self):
        self.reject("heating_rhs_cells=216 cooling_rhs_cells=0",
                    "heating_rhs_cells=216 cooling_rhs_cells=1")

    def test_two_level_errors_cancel_in_global_sum(self):
        edited = self.text.replace("leaf_updates=216 heating_rhs_cells=216",
                                   "leaf_updates=217 heating_rhs_cells=216",1)
        edited = edited.replace("leaf_updates=34230437 heating_rhs_cells=34230383",
                                "leaf_updates=34230436 heating_rhs_cells=34230382",1)
        self.assertIn("leaf_updates=217 heating_rhs_cells=216",edited)
        self.assertIn("leaf_updates=34230436 heating_rhs_cells=34230382",edited)
        with self.assertRaises(AssertionError):
            c.cooling(edited,self.parent)


if __name__ == "__main__":
    unittest.main()
