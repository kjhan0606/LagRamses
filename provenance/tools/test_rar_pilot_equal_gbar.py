"""Synthetic tests for the pilot-only acceleration match calculation."""
import io
import json
import unittest
from zipfile import ZipFile

import numpy as np

from rar_pilot_equal_gbar import assess, read_baryons


def flat(n):
    r = np.arange(1., n+1)
    return np.column_stack((r, 20*np.sqrt(r), np.zeros((n, 2))))


class Matches(unittest.TestCase):
    def test_disjoint_count_and_null(self):
        result = assess(flat(12))
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["robust"]["scan"][0]["disjoint_spans"], 2)
        self.assertGreater(result["robust"]["scan"][0]["pairs"], 2)
        self.assertTrue(all(p["inner_kpc"][-1] < p["outer_kpc"][0] for p in result["pairs"]))
        for n in (1, 3, 5):
            self.assertIsNone(assess(flat(n))["nominal"]["closest"])

    def test_negative_gas_and_common_ml(self):
        data = flat(6)
        # At r=2 the effective v^2/r is -100 + 1000 M/L.
        data[1, 1:3] = [-np.sqrt(200), np.sqrt(2000)]
        result = assess(data)
        pair, = result["pairs"]
        self.assertAlmostEqual(pair["nominal_dex"], 0.)
        self.assertAlmostEqual(pair["robust_dex"], np.log10(2.))
        for ml in np.linspace(.3, .7, 101):
            self.assertLessEqual(abs(np.log10(400/(-100+1000*ml))), pair["robust_dex"]+1.e-13)
        self.assertEqual(result["robust"]["scan"][-1]["pairs"], 0)
        data[1, 1] = -np.sqrt(601)
        self.assertEqual(assess(data)["eligible_pairs"], 0)

    def test_pilot_columns_and_selection(self):
        with ZipFile(io.BytesIO(), "w") as z:
            z.writestr("NGC2403_rotmod.dat", "1 blind hidden -2 3 4 hidden hidden\n")
            np.testing.assert_array_equal(read_baryons(z, "NGC2403"), [[1,-2,3,4]])
            with self.assertRaisesRegex(ValueError, "pilot"):
                read_baryons(z, "other")

    def test_invalid_rings(self):
        with self.assertRaisesRegex(ValueError, "profile"):
            assess(flat(7)[::-1])
