"""Test radial limits before interpreting individual gas samples as rotation."""
import unittest

from g451_rotation_extent import streaming_intervals


def ring(radius, vphi, *, cell=0.10, radial=1., dispersion=1., centre_hits=0):
    return dict(r_kpc=radius, vphi_kms=vphi, max_cell_kpc=cell, vr_rms_kms=radial,
                sigma_phi_kms=dispersion, centre_hits=centre_hits)


class GasStreamingTests(unittest.TestCase):
    def test_signed_intervals_end_at_gaps_and_reversals(self):
        result = streaming_intervals([
            ring(.25, 5., cell=.2), ring(.5, 5.), ring(1., 5.),
            ring(2., -5.), ring(4., -5.), ring(8., -5., radial=5.),
            ring(16., -5.), ring(32., -5., centre_hits=1),
        ])
        self.assertEqual(result["intervals"], [
            dict(direction=1, sampled_radii_proper_kpc=[.5, 1.]),
            dict(direction=-1, sampled_radii_proper_kpc=[2., 4.]),
        ])
        self.assertEqual(result["isolated_samples"], [dict(radius_proper_kpc=16., direction=-1)])
        self.assertEqual(result["outermost_interval_sample_proper_kpc"], 4.)
        self.assertEqual(result["samples"][0]["flags"], ["radial_resolution"])
        self.assertEqual(result["samples"][-1]["flags"], ["centre_cell"])

    def test_single_streaming_sample_sits_outside_an_interval(self):
        result = streaming_intervals([ring(.25, 2., dispersion=3.),
                                      ring(.50, 2.), ring(1., 0.)])
        self.assertIsNone(result["outermost_interval_sample_proper_kpc"])
        self.assertEqual(result["isolated_samples"], [dict(radius_proper_kpc=.50, direction=1)])

    def test_invalid_radii_or_velocities(self):
        for bad in ([ring(.25, 1.), ring(.25, 2.)], [ring(.5, float("nan"))]):
            with self.subTest(rings=bad), self.assertRaises(ValueError):
                streaming_intervals(bad)

    def test_expansion_can_dominate_coherent_peculiar_streaming(self):
        rings = [dict(ring(r, 2., radial=0., dispersion=.1), vr_kms=0.) for r in (1., 2.)]
        self.assertEqual(streaming_intervals(rings)["outermost_interval_sample_proper_kpc"], 2.)
        result = streaming_intervals(rings, hubble_kms_per_kpc=3.)
        self.assertEqual(result["intervals"], [])
        self.assertEqual([r["vr_rms_kms"] for r in result["samples"]], [3., 6.])

    def test_proper_radial_scatter_survives_cancellation_of_the_mean(self):
        rings = [dict(ring(r, -2., radial=((3. * r)**2 + .25)**.5), vr_kms=-3. * r)
                 for r in (1., 2.)]
        result = streaming_intervals(rings, hubble_kms_per_kpc=3.)
        self.assertEqual(result["intervals"], [
            dict(direction=-1, sampled_radii_proper_kpc=[1., 2.])])
        for sample in result["samples"]:
            self.assertEqual(sample["vr_mean_proper_kms"], 0.)
            self.assertAlmostEqual(sample["vr_rms_kms"], .5)

    def test_proper_radial_frame_requires_consistent_first_and_second_moments(self):
        rings = [dict(ring(1., 2., radial=1.), vr_kms=-1.5)]
        with self.assertRaisesRegex(ValueError, "Inconsistent peculiar radial velocity moments"):
            streaming_intervals(rings, hubble_kms_per_kpc=3.)


if __name__ == "__main__":
    unittest.main()
