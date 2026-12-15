"""The auxiliary scheme may repair only an intermediate signed energy."""
import unittest
import numpy as np
from paired_dual_audit import phases, budget


def sample(negative=2):
    text = []
    for s in range(2):
        for p in range(2 if s else 5):
            for lev, count in ((4,4032),(5,512)):
                u = 3 if s or p>2 else (4 if p==2 else 2)
                low = -1 if not s and p==negative and lev==4 else 1
                text.append(f"RAR_SONIC_BUDGET {s} {lev} {p} {count} 1 0 0 0 10 {u} 1 {low} 5")
    return "\n".join(text)


class BudgetTests(unittest.TestCase):
    def test_signed_precommit(self):
        stat,t = budget(*phases(sample(),1,4))
        self.assertEqual(stat["first_precommit_nonpositive_update"],1)
        self.assertEqual(stat["precommit_nonpositive_steps_by_level"],[1,0])
        np.testing.assert_allclose(t[1],[1.5,-.5,-.1])

    def test_bad_committed_state(self):
        for i in (0,1,3,4):
            with self.assertRaises(ValueError):
                phases(sample(i),1,4)
        with self.assertRaises(ValueError):
            phases(sample()+"\n"+sample(),1,4)

    def test_bad_flux(self):
        hist,entry = phases(sample(),1,4)
        hist[0,2,1,4] += 1.
        with self.assertRaises(ValueError):
            budget(hist,entry)
