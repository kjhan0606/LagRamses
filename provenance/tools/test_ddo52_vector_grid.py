import unittest

import numpy as np

from ddo154_fixed_field import KPC_CM
from ddo52_vector_grid import (GAP, MESHES, REDUCTIONS, disc_plane_force_components,
                               summarize, sweep)
from ddo52_vector_response import local_projection


class VectorGrid(unittest.TestCase):
    def test_nested(self):
        force = np.random.default_rng(7).normal(size=(3, 16, 16, 16))
        args = force, np.arange(1., 4.), {"unit_length_cm": 16*KPC_CM}
        old = disc_plane_force_components(*args)
        new = disc_plane_force_components(*args, nphi=1024)
        for a, b in zip(old, new):
            np.testing.assert_array_equal(a, b[:, ::16])

    def test_opposite_sides(self):
        radial = np.full((3, 1024), 1e-11)
        tangent = radial * 0.3
        field = local_projection(radial, tangent)
        field[1] *= 1 + 0.1*np.cos(2*np.pi*np.arange(1024)/1024)
        for row in sweep((radial, tangent, field)):
            if row["selection"] == "full_ring":
                self.assertAlmostEqual(row[GAP], 0)
            elif row["selection"] == "positive_major_axis":
                self.assertGreater(row[GAP], 0)
            else:
                self.assertLess(row[GAP], 0)
        field[0, 1] = np.nan
        with self.assertRaises(ValueError):
            list(sweep((radial, tangent, field)))

    def test_drift_and_bridge(self):
        radial = np.full((3, 1024), 1e-11)
        base = list(sweep((radial, radial, radial)))
        rows = [dict(r, weighting=w, mesh=m) for w in REDUCTIONS for m in MESHES for r in base]
        refs = [r.copy() for r in rows if r["mesh"] == 256 and r["nphi"] == 64]
        for row in rows:
            row[GAP] = (row["mesh"]-256)/128 + (row["nphi"]-64)/64
        for ref in refs:
            ref[GAP] = 0
        drift = summarize(rows, refs)
        self.assertEqual(len(drift), 36)
        self.assertEqual(drift[0]["last_change_dex"], 2)
        self.assertFalse(drift[0]["same_sign"])
        self.assertEqual(drift[3]["last_change_dex"], 12)
        with self.assertRaises(ValueError):
            summarize(rows[:-1]+rows[:1], refs)
        refs[-1]["vector_dex"] += 1e-6
        with self.assertRaises(AssertionError):
            summarize(rows, refs)
