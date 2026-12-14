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

    def test_inward_constraint_and_reversal(self):
        from ddo52_vector_grid import sector_bound, sector_rows
        b = np.array([[2., 4.], [3., 5.]])
        q = np.array([[6., 1.], [5., 6.]])
        gap, halo, error = sector_bound(b, q)
        np.testing.assert_allclose([gap, halo, error], [[2, -4], [3, 0], [1, 3]])
        np.testing.assert_allclose(sector_bound(b[::-1], q[::-1]), [-gap, halo, error])
        radial = np.ones((3, 1024))
        field = radial + 2
        field[1, np.cos(2*np.pi*np.arange(1024)/1024) > 0] += 4
        rows = list(sector_rows((radial, radial*0, field)))
        self.assertEqual(len(rows), 9)
        for row in rows:
            self.assertEqual(row["min_max_error_m_s2"], 2 if row["angle_arcsec"] == 72 else 0)

    def test_archived_medians(self):
        import csv
        from ddo52_vector_grid import RESULTS, sector_bound, sha256
        path = RESULTS / "ddo52_fixed_field_1657967/primary_azimuthal_sensitivity.csv"
        self.assertEqual(sha256(path), "4f6205644053ce0f72eb031a7135decfe2c289aa7a8aa76b40225c32ccdc61a0")
        with path.open() as f:
            table = {(r["weighting"], r["model"], r["selection"]):
                     [float(r[f"g_{k}_m_s2"]) for k in ("left", "centre", "right")]
                     for r in csv.DictReader(f)}
        for w, expected in (("natural", [0.303786, -2.403648, 0.365879]),
                            ("robust", [0.100676, -2.874488, 0.325633])):
            def pair(model):
                return np.array([table[w, model, side+"_major_axis"] for side in ("positive", "negative")])
            b = pair("newtonian")
            for model in ("dc14_plus_baryons", "nfw_plus_baryons"):
                np.testing.assert_allclose(sector_bound(b, pair(model))[2], 0, atol=1e-26)
            gap, halo, error = sector_bound(b, pair("qumond"))
            np.testing.assert_allclose(gap*5e11, expected, rtol=0, atol=5e-7)
            np.testing.assert_allclose(error*1e12, np.abs(expected), rtol=0, atol=5e-7)
            self.assertTrue(np.all(np.diff(halo*np.square([36, 72, 108])) > 0))
