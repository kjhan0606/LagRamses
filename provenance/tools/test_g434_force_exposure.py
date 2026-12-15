from unittest import TestCase
from lcdm_g434_force_exposure import exposure
from lcdm_g434_cic_audit import summarize, CHILDREN
from test_g434_cic_audit import example


class Exposure(TestCase):
    def test_coarse_fallback_not_double_counted(self):
        stage = summarize(example(),2)["move"]
        row = exposure(stage)
        self.assertEqual(row["host_below_L12"],2)
        self.assertEqual(row["L12_fallback"],2)
        self.assertEqual(row["fraction_below_L12"],4/CHILDREN)
        self.assertFalse(row["all_L12_calls_have_full_count"])
        stage["traced_below_L12"] += 1
        with self.assertRaises(ValueError):
            exposure(stage)
