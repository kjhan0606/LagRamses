"""Small arithmetic and log-layout tests without snapshots."""
import math
import unittest
from g451_bh_sums import budget, event_pair


class BlackHoleBudget(unittest.TestCase):
    def test_equal_totals_do_not_erase_opposite_differences(self):
        u = math.ulp(1.)
        result = budget([(1.,1.+u), (1.+u,1.)])
        self.assertEqual(result["signed_sum_of_changes"], 0.)
        self.assertEqual(result["sum_of_absolute_changes"], 2*u)
        self.assertEqual(result["max_change_in_local_ulps"], 1.)
        self.assertEqual(result["changed_events"], 2)

    def test_lost_small_contribution_and_zero(self):
        row = budget([(1.,1.), (1.e-100,2.e-100)])
        self.assertEqual(row["expanded"], row["control"])
        self.assertEqual(row["signed_sum_of_changes"], 1.e-100)
        self.assertIsNone(budget([(0.,0.)])["absolute_changes_over_absolute_control"])

    def test_schema_and_rejections(self):
        for n in [18,19]:
            x = "4 5 123 2".split()+[str(n)]+" -16. 1. 10. 9. .1 6.".split()+["1."]*(2*n)+["-2","3","4"]
            key, (a,b) = event_pair(x,x,n)
            self.assertEqual(key,(4,2))
            self.assertEqual(a, (10.,9.,6.,-2.,3.,4.))
            self.assertEqual(a,b)
            for index, value in [(2,"125"),(9,".2"),(11,"7"),(-4,"8"),(-1,"nan"),(8,"8.")]:
                y = x.copy()
                y[index] = value
                with self.assertRaises(ValueError):
                    event_pair(x,y,n)
            with self.assertRaises(ValueError):
                event_pair(x,x[:-1],n)
