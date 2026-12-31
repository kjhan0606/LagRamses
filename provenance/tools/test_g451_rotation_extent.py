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


if __name__ == "__main__":
    unittest.main()
