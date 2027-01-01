"""Synthetic ring tests for the velocity moment inequality."""
import math
import random
import unittest

from g451_flow_fraction import evaluate, upper_weight, ring_metrics, summary
from ramses_snapshot_units import M_PER_KPC


class FlowWeight(unittest.TestCase):
    def test_boundary(self):
        self.assertEqual(upper_weight(1., 0., 0.), 0.)
        self.assertEqual(upper_weight(-5., 0., 1.), 1.)
        self.assertEqual(upper_weight(1., 0., 1.), 1.)
        self.assertAlmostEqual(upper_weight(3., 4., 0.), .64)
        self.assertAlmostEqual(upper_weight(10., 0., 3.), .09)
        for wrong in (-1., math.inf, math.nan):
            with self.assertRaises(ValueError):
                upper_weight(2., wrong, 0.)

    def test_equality_with_opposite_senses(self):
        # A quarter at V_R=|V_phi|=1 split into opposite senses,
        # three quarters at V_R=3 without azimuthal motion.
        self.assertAlmostEqual(upper_weight(2.5, math.sqrt(.75), .5), .25)

    def test_correlated_samples(self):
        rng = random.Random(451)
        for _ in range(250):
            w = [rng.random()**3 for _ in range(64)]
            def mean(x):
                return sum(a*b for a,b in zip(w,x,strict=True))/sum(w)
            radial = [rng.gauss(3., 1.) for _ in w]
            transverse = [rng.choice((-1,1))*(4.-x+rng.gauss(0.,.2)) for x in radial]
            mu = mean(radial)
            scatter = math.sqrt(mean([(x-mu)**2 for x in radial]))
            v = math.sqrt(mean([x*x for x in transverse]))
            fraction = mean([x <= abs(y) for x,y in zip(radial,transverse)])
            self.assertLessEqual(fraction, upper_weight(mu, scatter, v)+1e-14)

    def test_expansion_and_gravity(self):
        ring = dict(vr_kms=-1., vr_rms_kms=1., vphi_kms=0., sigma_phi_kms=1., r_kpc=2.,
                    centre_hits=0, max_cell_kpc=1., inward_m_s2=-1.e6/M_PER_KPC)
        metrics = ring_metrics(ring, 2., 1.5e6/M_PER_KPC)
        self.assertTrue(metrics["resolved"])
        self.assertAlmostEqual(metrics["vr_le_abs_vphi_upper"], 1./9)
        self.assertEqual(metrics["streaming_over_gravity"], 0.)
        self.assertAlmostEqual(metrics["second_moment_over_gravity"], .25)
        self.assertIsNone(ring_metrics(ring, 2., 0.)["second_moment_over_gravity"])
        ring["centre_hits"] = 1
        self.assertFalse(ring_metrics(ring, 2., 0.)["resolved"])

    def test_join(self):
        ring = dict(vr_kms=0., vr_rms_kms=0., vphi_kms=1., sigma_phi_kms=0., r_kpc=2.,
                    centre_hits=0, max_cell_kpc=.1, inward_m_s2=0.)
        frame = dict(profiles={"tag":dict(rings=[ring])}, selections={"tag":"tag"})
        frames = {("epoch","q"):frame}
        headers = {"q":dict(H0=250., omega_m=1., omega_l=0., omega_k=0.)}
        row = dict(epoch="epoch", model="q", centre="tag", radius_proper_kpc=2., redshift=3.,
                   hubble_speed_kms=4., vr_mean_peculiar_kms=0., vr_rms_peculiar_kms=0.,
                   vphi_kms=1., sigma_phi_kms=0., vr_mean_proper_kms=4., vr_rms_proper_kms=4.,
                   resolved="True")
        report = summary(evaluate([row], frames, headers))
        self.assertAlmostEqual(report["max_tag"]["vr_le_abs_vphi_upper"], 1./16)
        with self.assertRaises(ValueError):
            evaluate([], frames, headers)
        with self.assertRaises(ValueError):
            evaluate([dict(row, hubble_speed_kms=3.)], frames, headers)


if __name__ == "__main__":
    unittest.main()
