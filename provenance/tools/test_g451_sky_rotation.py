import unittest
from unittest.mock import patch

import numpy as np

from g451_sky_rotation import add_projected, paired_views, projection, summarize_ring


class SkyRotationTest(unittest.TestCase):
    def recover(self, phi, width):
        radius = 2.
        frame = projection(np.array([0., 0., 1.]), .3, np.deg2rad(60))
        major, minor, normal = frame[:3]
        radial = np.cos(phi)[:, None]*major + np.sin(phi)[:, None]*minor
        tangential = np.cross(normal, radial)
        position = radius*radial
        velocity = 80.*tangential + 12.*radial + 7.*normal
        mass = 2.+np.cos(phi)
        gram = np.zeros((1, 3, 3))
        rhs = np.zeros_like(gram)
        quality = np.zeros((1, 3))
        for ids in np.array_split(np.arange(len(mass)), 3):
            add_projected(gram, rhs, quality, frame, [1.5, 2.5], position[ids], velocity[ids],
                          mass[ids], width, .5)
        return summarize_ring(gram[0], rhs[0], quality[0])

    def test_known_rotation_and_radial_streaming(self):
        fit = self.recover(np.arange(64)*2*np.pi/64, .05)
        self.assertEqual(fit["status"], "ok")
        self.assertAlmostEqual(fit["azimuthal_only_kms"], 80.)
        self.assertAlmostEqual(fit["peculiar_kms"], 80.)
        self.assertAlmostEqual(fit["hubble_kms"], 0.)
        self.assertAlmostEqual(fit["projected_kms"], 80.)
        self.assertAlmostEqual(fit["sine_first_harmonic_kms"], 13.)

    def test_inadequate_coverage_preserves_native_result(self):
        self.assertEqual(self.recover(np.zeros(48), .05)["status"], "insufficient_azimuthal_support")
        fit = self.recover(np.arange(64)*2*np.pi/64, .5)
        self.assertEqual(fit["status"], "underresolved")
        self.assertAlmostEqual(fit["projected_kms"], 80.)
        with patch("g451_sky_rotation.measure") as read:
            self.assertEqual(paired_views({}, dict(stage="z39", common_streaming_rings=[]))["status"],
                             "no_common_stellar_streaming")
            read.assert_not_called()

    def test_observer_envelope_at_common_radius(self):
        report = dict(stage="z19", common_streaming_rings=[dict(radius_kpc=2.)],
                      proper_radii_kpc=[1., 2., 4.], models={})
        for m, speed in (("l", 70.), ("q", -80.)):
            row = dict(vphi_kms=speed, g_bar={"fine": 1e-10})
            report["models"][m] = dict(group=m, rings=[row]*3)

        def views(path, m, edges, aperture):
            self.assertAlmostEqual(aperture, 8.)
            speed = report["models"][m]["rings"][1]["vphi_kms"]
            return dict(views=[dict(inclination_deg=i, rings=[
                dict(status=status, projected_kms=v)]*3) for i in (45, 60, 75)
                for status, v in (("ok", speed-5), ("ok", speed+5), ("ok", -speed), ("underresolved", speed))])

        with patch("g451_sky_rotation.measure", side_effect=views):
            result = paired_views(dict(l=None, q=None), report)
        for view in result["common_streaming_rings"][0]["inclinations"]:
            self.assertEqual(view["residuals_dex"]["q"]["views"], 2)
            self.assertEqual(view["view_support"]["q"], dict(total=4, resolved=3, same_sense=2))
            self.assertEqual(view["projected_speed_kms"]["q"], dict(min=75., median=80., max=85.))
            limits = view["q_minus_l_dex"]
            self.assertAlmostEqual(limits["min"], 2*np.log10(75/75))
            self.assertAlmostEqual(limits["max"], 2*np.log10(85/65))


if __name__ == "__main__":
    unittest.main()
