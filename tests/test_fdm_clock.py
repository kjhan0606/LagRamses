"""Synthetic recursive calls with variable child intervals and optional clock lag."""
import unittest

from check_fdm_clock import audit


def record(step, level, cycle, children, start, dt, *, wave=None, selected=None, hjm=0):
    values = (start,start+dt,dt if wave is None else wave,dt if selected is None else selected,dt)
    return f"RAR_FDM_CLOCK_V1 {step} {level} {cycle} {children} {hjm} "+" ".join(f"{x:.16E}" for x in values)


class ClockTest(unittest.TestCase):
    def tree(self):
        return [record(4,7,1,0,-1.,.03125),record(4,6,1,1,-1.,.03125),
                record(4,7,1,0,-.96875,.015625),record(4,6,2,1,-.96875,.015625),
                record(4,5,1,2,-1.,.046875,selected=.0625,hjm=1),
                record(5,5,1,0,-.953125,.125,hjm=1)]

    def test_retimed_tree_and_derefinement(self):
        result = audit(self.tree(),5,2,start=4)
        self.assertTrue(result["matched"])
        self.assertEqual(result["levels"][5]["changed_after_selection"],1)
        self.assertEqual(result["levels"][5]["representation"],"hjm")
        self.assertEqual(result["levels"][7]["calls"],2)
        self.assertEqual(result["levels"][6]["gas_elapsed"],.046875)

    def test_equal_elapsed_hides_lag(self):
        lines = [record(0,5,1,0,-.5,.125,wave=0.),record(1,5,1,0,-.375,.125,wave=.25)]
        result = audit(lines,5,2)
        self.assertFalse(result["matched"])
        self.assertEqual(result["mismatch_count"],2)
        self.assertEqual(result["first_mismatch"]["step"],0)
        self.assertEqual(result["levels"][5]["zero_fdm_calls"],1)
        self.assertEqual(result["levels"][5]["fdm_elapsed"],result["levels"][5]["gas_elapsed"])

    def test_early_parent_call(self):
        lines = self.tree()
        lines[4] = record(4,5,1,2,-1.,.046875,wave=.0625,selected=.0625,hjm=1)
        result = audit(lines,5,2,start=4)
        self.assertEqual(result["mismatch_count"],1)
        self.assertEqual(result["first_mismatch"]["level"],5)

    def test_incomplete_or_inconsistent_tree(self):
        lines = self.tree()
        for damaged in (lines[1:],lines[:-1],lines+[lines[0]],lines[:2]+lines,
                        [lines[0].replace("7 1 0","7 2 0")]+lines[1:],
                        [record(4,7,1,0,-1.,.015625)]+lines[1:],
                        [lines[0].replace("-1.0000000000000000E+00","nan")]+lines[1:]):
            with self.subTest(damaged=damaged),self.assertRaises(ValueError):
                audit(damaged,5,2,start=4)
