import unittest
import numpy as np

from mhongoose_recovery import (CONTROL, REPS, accepted, decision, draw, geometry, response)
from mhongoose_transfer import operator


class Recovery(unittest.TestCase):
    def test_frozen_apertures(self):
        fit = dict(ring_sum_weights=(operator()[0]/4).tolist(), triplet_weights=[.25],
                   retained=[0], basis_indices=[0])
        w, used = decision(fit)
        self.assertEqual(int(used.sum()), 3*22)
        self.assertTrue(used[2*22])
        self.assertEqual(w[2*22], 0.)
        self.assertAlmostEqual(w.sum(), 0.)
        self.assertAlmostEqual(np.abs(w).sum(), 1.)

    def test_noise(self):
        xy = np.array([[0., 0.], [2., 0.]])
        w = np.array([.5, -.5])
        self.assertAlmostEqual(response(xy, np.eye(2), w), np.sqrt((1.-np.exp(-1))*.5))
        self.assertAlmostEqual(response(xy+15, np.eye(2), w), response(xy, np.eye(2), w))

    def test_random_fields(self):
        d = draw(0., 1., np.zeros(12), np.random.default_rng(14))
        self.assertEqual(d["p100"], .5)
        self.assertEqual(d["correct"], d["streaming_correct"])
        self.assertLess(abs(d["correct"]/REPS-.5), .04)
        b = draw(-1., 1., np.ones(12), np.random.default_rng(15))
        self.assertLess(b["p025"], b["p100"])
        self.assertGreater(b["streaming_correct"], b["correct"])

    def test_selection(self):
        names = ["qumond", "nfw_+0.000_+0.000", "dc14_+0.000_+0.000", "empirical", "smooth"]
        self.assertEqual([sum(accepted(c, n) for n in names) for c in CONTROL], [2, 3, 5])

    def test_offsets(self):
        from astropy.coordinates import SkyCoord
        ref = SkyCoord("22h57m20.23s", "-41d04m28.1s")
        other = SkyCoord(ref.ra.deg+.006, ref.dec.deg, unit="deg")
        meta = dict(photometry=dict(p3_ra_deg=other.ra.deg, p3_dec_deg=other.dec.deg),
                    offset_arcsec=other.separation(ref).arcsec)
        loc = list(geometry(meta, "NGC7424"))
        self.assertEqual(len(loc), 42)
        for _, d, _, p in loc:
            self.assertAlmostEqual(other.separation(p).arcsec, d, places=6)


if __name__ == "__main__":
    unittest.main()
