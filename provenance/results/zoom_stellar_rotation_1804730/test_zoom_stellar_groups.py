import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse.csgraph import connected_components

from zoom_stellar_groups import groups, measure


class StellarAssociations(unittest.TestCase):
    def test_periodic_chain(self):
        xyz = np.zeros((6, 3))
        xyz[:, 0] = [.995, .005, .015, .3, .307, .7]
        result = groups(xyz, np.array([1., 2., 1., 5., 1., 2.]), np.arange(1, 7), 100., 1.1, 2)
        self.assertEqual([x["first_star_id"] for x in result], [4, 1])
        self.assertEqual(result[1]["stars"], 3)
        np.testing.assert_allclose(result[1]["centre_box"], [.005, 0, 0], atol=1.e-12)
        self.assertAlmostEqual(result[1]["half_mass_radius_kpc"], 0.)

    def test_periodic_all_pairs(self):
        rng = np.random.default_rng(451)
        xyz = np.vstack((rng.random((250, 3)), rng.normal(0, .017, (200, 3)) % 1.))
        ids = rng.permutation(np.arange(1, len(xyz)+1))
        dx = xyz[:, None] - xyz
        dist = np.linalg.norm(dx - np.rint(dx), axis=-1)
        for link in (.04, .1, .21):
            _, labels = connected_components(dist <= link, directed=False)
            expected = {ids[labels == i].min(): int(np.sum(labels == i)) for i in np.unique(labels)}
            rows = groups(xyz, np.ones(len(ids)), ids, 1., link, 1)
            self.assertEqual({r["first_star_id"]: r["stars"] for r in rows}, expected)

    def test_families_and_current_mass(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"test.h5"
            with h5py.File(path,"w") as h:
                h.create_group("header").attrs.update(aexp=1., h0=70., omega_m=.3, boxlen_ini=.07)
                p = h.create_group("particles")
                p.attrs["npart_total"] = 5
                p["ptypep"] = [0, 1, 1, 2, 1]
                p["mass"] = [.5, .01, .02, .1, 0.]
                p["identity"] = [5, 6, 7, 8, 9]
                p["x_1"] = [.5, .5, .51, .5, .5]
                p["x_2"] = p["x_3"] = np.zeros(5)
            result = measure(path, 1.1, 2)
            self.assertEqual(result["positive_mass_stars"], 2)
            self.assertEqual(result["zero_mass_stars"], 1)
            row, = result["groups"]
            self.assertEqual(row["first_star_id"], 6)
            self.assertAlmostEqual(row["half_mass_radius_kpc"], 1./3.)
            self.assertAlmostEqual(row["stellar_mass_msun"] / (.03*2.77536627e11*.7**2*.3*.1**3), 1.)
