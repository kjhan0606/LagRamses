import unittest
import numpy as np

from ddo154_pressure_bends import evaluate, profile


class PressureTest(unittest.TestCase):
    def setUp(self):
        self.t = np.zeros((26, 12))
        self.t[:, 0] = np.arange(15, 391, 15)
        self.t[:, [2, 3, 4, 6, 7]] = [40., 1., 9., 41., 2.]
        r = profile(self.t)[0]
        self.pairs = [dict(observation=dict(radii_kpc=r[j:j+6], weights=[1,-2,1,-1,2,-1],
                                            v_km_s=[40.]*6, errors_km_s=[1.]*6),
                           qumond_dex=0., nfw_dex=[0.]*18) for j in range(2)]

    def test_common_speed_factor(self):
        result = evaluate(self.pairs, *profile(self.t))
        np.testing.assert_allclose(result["pressure_shift_dex"], 0., atol=1.e-13)
        self.assertEqual(len(result["cases"]), 5)
        for case in result["cases"].values():
            self.assertEqual(case["qumond"]["status"], "compatible")

    def test_one_shared_ring(self):
        self.t[9, 6] = 50.
        self.t[9, 4] = 30.
        result = evaluate(self.pairs, *profile(self.t))
        expected = 2*np.log10(50/41)*np.array([-2., 1.])
        np.testing.assert_allclose(result["pressure_shift_dex"], expected)
        cases = result["cases"]
        np.testing.assert_allclose(np.subtract(cases["iorio_circular"]["observed_dex"],
                                               cases["rotation_circular_errors"]["observed_dex"]), expected)

    def test_wrong_geometry_and_shared_values(self):
        self.t[7, 0] += .1
        with self.assertRaises(ValueError):
            profile(self.t)
        self.t[7, 0] = 120.
        self.pairs[1]["observation"]["v_km_s"][0] += 1.
        with self.assertRaises(ValueError):
            evaluate(self.pairs, *profile(self.t))
