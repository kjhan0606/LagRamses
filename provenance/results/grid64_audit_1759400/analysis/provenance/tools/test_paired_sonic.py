import unittest
import numpy as np

from paired_sonic import ledger, leaf_keys, entropy


class TestBudgets(unittest.TestCase):
    def setUp(self):
        self.lines = ["RAR_SONIC_SLOPE_V1 1024 4608"]
        self.raw = []
        for s in (0,1):
            for lev in (4,5):
                keys = leaf_keys(lev)
                n = len(keys)
                self.raw.extend([s,lev,k,1,1] for k in keys)
                for phase in range(5 if s==0 else 2):
                    v = n/8**lev
                    self.lines.append(f"RAR_SONIC_BUDGET {s} {lev} {phase} {n} {v} 0 0 0 {v} {v} 1 1 1")

    def test_sonic_stages(self):
        stat, entry = ledger("\n".join(self.lines),1,True)
        self.assertEqual(stat["limited_fraction"],1024/4608)
        self.assertEqual(stat["energy_flux_error"],0.)
        self.assertEqual(entropy(np.array(self.raw),1,entry)["K_ratio_failed_cell"],1.)

    def test_reject_bad_cells(self):
        _, entry = ledger("\n".join(self.lines),1,True)
        self.raw[0] = self.raw[1]
        with self.assertRaises(AssertionError):
            entropy(np.array(self.raw),1,entry)

    def test_ledger_coverage(self):
        for bad in (self.lines[1:],self.lines[:-1],self.lines+self.lines[-1:]):
            with self.assertRaises(ValueError):
                ledger("\n".join(bad),1,True)

    def test_transport_sum_and_thermal_sign(self):
        for idx in (-1,-5,-8):
            bad = self.lines.copy()
            tok = bad[3].split()
            tok[idx] = "-1" if idx==-1 else "0.4"
            bad[3] = " ".join(tok)
            with self.assertRaises(ValueError):
                ledger("\n".join(bad),1,True)
