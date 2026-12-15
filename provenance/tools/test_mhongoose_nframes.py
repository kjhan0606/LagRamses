import unittest

import numpy as np

from mhongoose_frames import NORMAL
from mhongoose_nframes import evaluate


class ShiftTest(unittest.TestCase):
    def test_translated_fields(self):
        gas = np.ones((2, 2, 13, 2, 11))
        gas[:, :, 0, 0] += .2
        gas[:, :, 0, 1] -= .2
        gas[:, :, 4] = gas[:, :, 0, ::-1]
        shift = np.array([[.4, .6], [-.2, .3]]) @ NORMAL.T
        gas[:, 1, :, 0] += shift[:, None]
        gas[:, 1, :, 1] -= shift[:, None]
        result = evaluate(gas, gas, np.array([0, 2, 4]))
        self.assertAlmostEqual(result["lower_bound_dex"], np.log10(1.5), places=9)
        self.assertFalse(result["arbitrary_005"])
        self.assertEqual(evaluate(gas, gas, np.array([5, 7, 9]))["common_003"], "feasible")


if __name__ == "__main__":
    unittest.main()
