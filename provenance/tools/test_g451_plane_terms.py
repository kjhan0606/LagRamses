"""Checks for geometry, paired signs and exact legacy inputs."""
import unittest

import numpy as np

from g451_plane_terms import (FIELDS, RADII, fractions, geometry, medians,
                              verify_reference)
from g451_parent_ring_forces import project


class PlaneTerms(unittest.TestCase):
    def test_change_law_separately_from_source(self):
        v = np.ones((2, 5, 4, 3))
        v[:, 3:] = -1
        w = np.array([.1, .2, .3, .4])
        result = fractions(v, w)
        for k in ("gas_newton", "gas_qumond", "models"):
            self.assertEqual(result[k]["in_out"], 1.)
            self.assertEqual(result[k]["stable_opposite"], 1.)
        for k in ("law_l", "law_q", "remove_cdm"):
            self.assertEqual(result[k]["fine_opposite"], 0.)
        v[0, 1, 0] = -1
        v[:, 2, 1, 2] = -1
        v[1, 2, 2] = 0.
        v[:, 1, 3] = -1
        pair = fractions(v, w)["law_l"]
        np.testing.assert_allclose([pair[k] for k in ("out_in", "zero", "mesh_disagreement",
            "unstable", "coarse_opposite", "fine_opposite", "stable_opposite")],
            [.4, .3, .4, .6, .5, .4, .4])
        with self.assertRaises(AssertionError):
            fractions(v, w*2.)

    def test_periodic_geometry_and_conventions(self):
        centres = [[.99, .5, .5], [.5, .5, .5]]
        axes = [[0., 0., 1.], [0., 1., 0.]]
        directions = geometry(centres, axes, 128.)
        field = np.zeros((3, 32, 32, 32))
        field[0] = np.cos(2*np.pi*(np.arange(32)+.5)/32.)[:, None, None]
        for m, c in zip(("l", "q"), centres):
            pts, rays = directions[m]
            self.assertTrue(((pts >= 0) & (pts < 1)).all())
            delta = ((pts[1:]-c+.5) % 1.-.5).reshape(rays.shape)*128.
            np.testing.assert_allclose(delta, RADII[:, None, None, None]*rays, atol=1.e-12)
            a = project(field, pts, rays)
            b = project(field+2., pts, rays)
            np.testing.assert_allclose(a, b, atol=1.e-14)
            sample = dict(newtonian=a, qumond=-a)
            result = medians((sample, sample, 2*a))
            self.assertEqual(result.shape, (5, 3, 2, 3))
            np.testing.assert_array_equal(result[0, :, :, 1], 2*np.median(a[..., ::2], axis=-1))
            np.testing.assert_array_equal(result[1], -result[2])

    def test_reference_detects_swapped_fields(self):
        values = np.arange(2*5*3*2*3).reshape((2, 5, 3, 2, 3))
        reference = {"frames": {}}
        for k, m in enumerate(("l", "q")):
            reference["frames"][m] = [
                dict(radius_proper_kpc=r, parent_resolved=True, native_amr_resolved=True,
                     inward_median_m_s2=dict(zip(FIELDS, values[k, :, i, k, 1])))
                for i, r in enumerate(RADII)]
        verify_reference(values, reference)
        with self.assertRaises(AssertionError):
            verify_reference(values[:, ::-1], reference)


if __name__ == "__main__":
    unittest.main()
