import unittest
from g451_q29_gravity import background, measure, changes, plane_angle, profile
from ramses_snapshot_units import M_PER_KPC


class RingTest(unittest.TestCase):
    def setUp(self):
        self.bg = background(dict(aexp=1., H0=100., omega_m=1., omega_l=0., omega_k=0.))
        self.ring = dict(r_kpc=2., max_cell_kpc=1., centre_hits=0, vr_kms=.1,
                         inward_m_s2=-5000./M_PER_KPC)

    def test_partial_cancellation(self):
        row = measure(self.ring, self.bg)
        self.assertAlmostEqual(row["relative_over_H2R"], .25)
        self.assertAlmostEqual(row["opposed_fraction"], .5)
        self.assertAlmostEqual(row["vr_proper_kms"], .3)

    def test_sign_is_free(self):
        self.assertLess(measure(dict(self.ring, inward_m_s2=-1.e-12), self.bg)["relative_si"], 0)
        bg = background(dict(aexp=1., H0=100., omega_m=.3, omega_l=.7, omega_k=0.))
        row = measure(dict(self.ring, inward_m_s2=0.), bg)
        self.assertAlmostEqual(row["relative_over_H2R"], -.55)
        self.assertIsNone(row["opposed_fraction"])

    def test_cuts(self):
        for change in (dict(centre_hits=1), dict(max_cell_kpc=1.001)):
            self.assertIsNone(measure(dict(self.ring, **change), self.bg))
        with self.assertRaises(ValueError):
            measure(dict(self.ring, inward_m_s2=float("nan")), self.bg)
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            profile(dict(status="measured", hubble_kms_per_kpc=.1,
                         profile=dict(rings=[self.ring])), self.bg)

    def test_plane(self):
        def frame(j):
            return dict(profile=dict(j_kpc_kms=j))
        a = frame([0, 0, 1])
        self.assertEqual(plane_angle(a, frame([0, 0, -2])), 0)
        self.assertEqual(plane_angle(a, frame([0, 1, 0])), 90)
        with self.assertRaises(ValueError):
            plane_angle(a, frame([0, 0, 0]))

    def test_matched_radii(self):
        def frame(x):
            return {2.: measure(dict(self.ring, vr_kms=x), self.bg)}
        row, = changes({1.: {}, **frame(.2)}, frame(.6), frame(.1))
        self.assertEqual(row["r_kpc"], 2.)
        d = row["vr_pec_over_HR"]
        self.assertAlmostEqual(d["fixed_position"], 2.)
        self.assertAlmostEqual(d["reselection"], -2.5)
        self.assertAlmostEqual(d["peak_to_peak"], -.5)
        with self.assertRaises(ValueError):
            changes(frame(.1), {}, frame(.3))
