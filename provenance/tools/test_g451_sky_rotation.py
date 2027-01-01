from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from g451_galaxy_figure import render, rotation_curves, stellar_mass, surface_archive
from g451_sky_rotation import (
    BEAM_FWHM_KPC, FWHM_TO_SIGMA, add_projected, beam_rings, convolve_moments, paired_views, projection, sky_grid,
    summarize_ring,
)


def synthetic_annulus(radius, offsets, weights, *, gradient=40., unequal_angles=False):
    """Thin disc with known angular and radial streaming at the chosen radius."""
    frame = projection(np.array([0., 0., 1.]), .35, np.deg2rad(60))
    major, minor, normal = frame[:3]
    phi = np.arange(64)*2*np.pi/64
    direction = np.cos(phi)[:, None]*major + np.sin(phi)[:, None]*minor
    tangent = np.cross(normal, direction)
    gram = np.zeros((1, 6, 6))
    rhs = np.zeros((1, 6, 3))
    quality = np.zeros((1, 6))
    for d, weight in zip(offsets, weights, strict=True):
        r = radius*(1+d)
        mass = np.full_like(phi, weight)
        if unequal_angles:
            mass *= 1 + .5*np.sin(phi + 4*d)
        velocity = (40*radius+gradient*(r-radius))*tangent + (9-3*r)*direction + (5+r)*normal
        add_projected(gram, rhs, quality, frame, [.7*radius, 1.41*radius], r*direction, velocity,
                      mass, .01, .2, radii=[radius])
    return summarize_ring(gram[0], rhs[0], quality[0], frame[4], radius)


class SkyRotationTest(unittest.TestCase):
    def test_matching_the_sample_radius_removes_a_false_rar_contrast(self):
        # Same velocity field. Only the relative brightness changes.
        estimates = [synthetic_annulus(1., [-.25, .25], w) for w in ([9., 1.], [1., 9.])]
        for row, mean in zip(estimates, [.8, 1.2], strict=True):
            self.assertEqual(row["status"], "ok")
            self.assertAlmostEqual(row["mean_emission_radius_kpc"], mean)
            self.assertAlmostEqual(row["annular_fit_kms"], 40.*mean)
            self.assertAlmostEqual(row["projected_kms"], 40.)
            self.assertAlmostEqual(row["sine_first_harmonic_kms"], 6.2)
        def contrast(key):
            return 2*np.log10(estimates[1][key]/estimates[0][key])
        self.assertAlmostEqual(contrast("annular_fit_kms"), .3521825181113625)
        self.assertAlmostEqual(contrast("projected_kms"), 0.)

    def test_radius_fit_handles_flat_and_declining_velocities(self):
        for gradient in (0., -10.):
            row = synthetic_annulus(2., [-.25, .04, .33], [1., 2., 6.],
                                    gradient=gradient, unequal_angles=True)
            self.assertEqual(row["status"], "ok")
            self.assertAlmostEqual(row["projected_kms"], 80.)
            self.assertAlmostEqual(row["sine_first_harmonic_kms"], 3.4)

    def test_one_sided_or_degenerate_radial_support(self):
        for side in (-1., 1.):
            row = synthetic_annulus(1., [.08*side, .2*side], [1., 3.])
            self.assertEqual(row["status"], "unbracketed_radius")
            self.assertNotIn("projected_kms", row)
            self.assertIn("annular_fit_kms", row)
        row = synthetic_annulus(1., [-.25, .25], [1., 1.e-6])
        self.assertEqual(row["status"], "insufficient_radial_support")
        self.assertNotIn("projected_kms", row)

    def test_finite_beam_cannot_rescue_an_unbracketed_ring(self):
        pixels = sky_grid(4., BEAM_FWHM_KPC)
        cube = np.zeros((5, len(pixels)-1, len(pixels)-1))
        before = synthetic_annulus(1., [.2], [1.])
        row, = beam_rings(cube, pixels, [.7, 1.41], .5, .5, [before], radii=[1.])
        self.assertEqual(row["status"], "unresolved_native_projection")
        self.assertEqual(row["unblurred_status"], "unbracketed_radius")

    def recover(self, phi, width, second_harmonic=0., *, peculiar_radial=12.):
        radius = 2.
        frame = projection(np.array([0., 0., 1.]), .3, np.deg2rad(60))
        major, minor, normal = frame[:3]
        radial = np.cos(phi)[:, None]*major + np.sin(phi)[:, None]*minor
        tangential = np.cross(normal, radial)
        position = radius*radial
        velocity = 80.*tangential + peculiar_radial*radial + 7.*normal
        velocity += second_harmonic * np.cos(2.*phi)[:, None] * minor
        mass = np.ones_like(phi) if second_harmonic else 2.+np.cos(phi)
        gram = np.zeros((1, 6, 6))
        rhs = np.zeros((1, 6, 3))
        quality = np.zeros((1, 6))
        for ids in np.array_split(np.arange(len(mass)), 3):
            add_projected(gram, rhs, quality, frame, [1.5, 2.5], position[ids], velocity[ids],
                          mass[ids], width, .5, radii=[radius])
        return summarize_ring(gram[0], rhs[0], quality[0], frame[4], radius)

    def test_known_rotation_and_radial_streaming(self):
        fit = self.recover(np.arange(64)*2*np.pi/64, .05)
        self.assertEqual(fit["status"], "ok")
        self.assertAlmostEqual(fit["azimuthal_only_kms"], 80.)
        self.assertAlmostEqual(fit["peculiar_kms"], 80.)
        self.assertAlmostEqual(fit["hubble_kms"], 0.)
        self.assertAlmostEqual(fit["projected_kms"], 80.)
        self.assertAlmostEqual(fit["sine_first_harmonic_kms"], 13.)

    def test_stationary_proper_radius_cancels_the_projected_hubble_flow(self):
        fit = self.recover(np.arange(64)*2*np.pi/64, .05, peculiar_radial=-1.)
        self.assertEqual(fit["status"], "ok")
        self.assertAlmostEqual(fit["sine_first_harmonic_kms"], 0.)
        self.assertAlmostEqual(fit["projected_kms"], 80.)

    def test_line_of_sight_residual_traces_the_omitted_velocity_harmonic(self):
        phi = np.arange(64)*2*np.pi/64
        ordinary = self.recover(phi, .05)
        self.assertLess(ordinary["los_fit_residual_rms_kms"], 1e-5)
        fit = self.recover(phi, .05, second_harmonic=8.)
        self.assertAlmostEqual(fit["projected_kms"], 80.)
        self.assertAlmostEqual(fit["sine_first_harmonic_kms"], 13.)
        self.assertAlmostEqual(fit["los_fit_residual_rms_kms"], 8. * np.sin(np.deg2rad(60)) / np.sqrt(2.))

    def test_inadequate_coverage_preserves_native_result(self):
        self.assertEqual(self.recover(np.zeros(48), .05)["status"], "insufficient_azimuthal_support")
        fit = self.recover(np.arange(64)*2*np.pi/64, .5)
        self.assertEqual(fit["status"], "underresolved")
        self.assertAlmostEqual(fit["projected_kms"], 80.)
        with patch("g451_sky_rotation.measure") as read:
            self.assertEqual(paired_views({}, dict(stage="z39", common_streaming_rings=[]), maps=True)["status"],
                             "no_common_stellar_streaming")
            read.assert_not_called()

    def test_observer_envelope_at_common_radius(self):
        report = dict(stage="z19", common_streaming_rings=[dict(radius_kpc=2.)],
                      proper_radii_kpc=[1., 2., 4.], models={})
        for m, speed in (("l", 70.), ("q", -80.)):
            row = dict(vphi_kms=speed, g_bar={"fine": 1e-10})
            report["models"][m] = dict(group=m, rings=[row]*3)

        def views(path, m, edges, aperture, *, radii, map_edges):
            np.testing.assert_array_equal(radii, [1., 2., 4.])
            self.assertIsNone(map_edges)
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


    def test_plots_independently_resolved_radii_in_each_model(self):
        radii = [.5, 1., 2., 4.]
        allowed = {"l": radii[:2], "q": radii[2:]}
        native = dict(stage="z4", proper_radii_kpc=radii, native_streaming_radii_kpc=allowed,
                      common_streaming_rings=[], models={m: dict(group=m, rings=[
                          dict(radius_kpc=r, vphi_kms=40. + r, vc_kms=45. + r, g_bar={"fine": 1e-10})
                          for r in radii]) for m in "lq"})
        with patch("g451_sky_rotation.measure") as measure:
            measure.return_value = dict(views=[
                dict(inclination_deg=60, rings=[dict(status="ok", projected_kms=38. + r) for r in radii])])
            projected = paired_views({"l": None, "q": None}, native)
        self.assertEqual(projected["status"], "evaluated")
        self.assertEqual(len(projected["streaming_rings"]), 4)
        self.assertFalse(projected["common_streaming_rings"])
        for model in "lq":
            x, gravity, streaming, fit = rotation_curves(native, projected, model)
            for values in (gravity, streaming, fit[1]):
                np.testing.assert_array_equal(x[np.isfinite(values)], allowed[model])

    def test_sky_moments_use_plane_of_sky_coordinates_and_add_repeated_pixels(self):
        frame = projection(np.array([0., 0., 1.]), 0., np.deg2rad(60))
        major, minor, normal, c, s = frame
        pos = 2 * major + minor + normal
        vel = 10 * minor + 3 * normal
        edges = sky_grid(4., BEAM_FWHM_KPC)
        cube = np.zeros((5, len(edges)-1, len(edges)-1))
        gram, rhs = np.zeros((1, 6, 6)), np.zeros((1, 6, 3))
        quality = np.zeros((1, 6))
        add_projected(gram, rhs, quality, frame, [1., 4.], np.array([pos, pos]),
                      np.array([vel, vel]), np.array([2., 3.]), .05, .5, radii=[2.], sky=(edges, cube))
        j, i = np.argwhere(cube[0] > 0)[0]
        self.assertEqual(np.searchsorted(edges, pos @ major, side="right")-1, i)
        self.assertEqual(np.searchsorted(edges, c-s, side="right")-1, j)
        peculiar = 10 + 3*c/s
        hubble = .5*(1+c/s)
        np.testing.assert_allclose(cube[:, j, i], [5., 40., 5*peculiar, 5*hubble, 5*(peculiar+hubble)**2])
        np.testing.assert_allclose(cube.sum(axis=(1, 2)), cube[:, j, i])

    def test_gaussian_blurs_flux_weighted_velocity_and_preserves_mass(self):
        widths = BEAM_FWHM_KPC
        pixels = sky_grid(8., widths)
        step = pixels[1] - pixels[0]
        centres = (pixels[1:] + pixels[:-1]) / 2
        x, y = np.meshgrid(centres, centres)
        sx, sy = .75, .95
        flux = np.exp(-.5*((x/sx)**2 + (y/sy)**2))
        velocity = 24 * x + 1.5
        hubble = .4*y
        moments = np.stack((flux, flux*velocity, flux*velocity, flux*hubble, flux*((velocity+hubble)**2+9.0)))
        use = (abs(x) < 2.5) & (abs(y) < 1.5)
        old = [dict(status="underresolved"), dict(status="ok")]
        edges = [.3, .6, 2.]
        reference = beam_rings(moments, pixels, edges, .5, 0., old, radii=[.4, 1.25])
        self.assertEqual(reference[0]["status"], "unresolved_native_projection")
        self.assertEqual(reference[1]["status"], "ok")
        self.assertAlmostEqual(reference[1]["projected_kms"], 24.*1.25, places=8)
        sin_inc = np.sqrt(.75)
        self.assertAlmostEqual(reference[1]["los_bulk_dispersion_rms_kms"], sin_inc*3.)
        for fwhm in widths[1:]:
            blurred = convolve_moments(moments, step, fwhm)
            sigma = fwhm * FWHM_TO_SIGMA
            expected = 24 * x[use] * sx**2 / (sx**2 + sigma**2) + 1.5
            np.testing.assert_allclose(blurred[2][use] / blurred[0][use], expected, rtol=1e-4, atol=1e-4)
            np.testing.assert_allclose(blurred[0].sum(), flux.sum(), rtol=1e-12)
            fit = beam_rings(moments, pixels, edges, .5, fwhm, old, radii=[.4, 1.25])
            self.assertEqual(fit[0]["status"], "unresolved_native_projection")
            self.assertEqual(fit[1]["status"], "ok")
            self.assertLess(fit[1]["projected_kms"], reference[1]["projected_kms"])
            self.assertAlmostEqual(fit[1]["projected_kms"], 24.*1.25*sx**2/(sx**2+sigma**2), delta=.001)
            self.assertGreater(fit[1]["brightness_effective_beam_areas"], 0.)
            bulk_variance = 9. + sigma**2 * (24.**2*sx**2/(sx**2+sigma**2) + .4**2*sy**2/(sy**2+sigma**2))
            self.assertAlmostEqual(fit[1]["los_bulk_dispersion_rms_kms"],
                                   sin_inc*np.sqrt(bulk_variance), delta=.002)

    def test_raster_contains_a_beam_on_the_aperture_boundary(self):
        pixels = sky_grid(16., BEAM_FWHM_KPC)
        cube = np.zeros((5, len(pixels)-1, len(pixels)-1))
        r = np.searchsorted(pixels, 16., side="right")-1
        cube[:, r, r] = [1., 5., 5., 2., 49.]
        blurred = convolve_moments(cube, pixels[1] - pixels[0], 1.)
        np.testing.assert_allclose(blurred.sum(axis=(1, 2)), [1., 5., 5., 2., 49.], rtol=1e-12)

    def test_stellar_map_uses_only_local_live_stars_across_the_periodic_edge(self):
        with TemporaryDirectory() as temp:
            with h5py.File(Path(temp) / "particles.h5", "w") as handle:
                group = handle.create_group("particles")
                group.attrs["npart_total"] = 4
                group["ptypep"] = [1, 0, 1, 1]
                group["mass"] = [2., 20., 3., 0.]
                group["x_1"] = [.02, .02, .15, .97]
                group["x_2"] = [.49, .49, .50, .51]
                group["x_3"] = [.50, .50, .50, .50]
                image = stellar_mass(group, [.98, .50, .50], 100., 8., 10.,
                                     np.eye(3)[:2], [-8., 0., 8.])
        np.testing.assert_array_equal(image, [[0., 20.], [0., 0.]])

    def test_figure_uses_verified_common_radii_and_pixel_mass(self):
        radii = [.5, 1., 2., 4.]
        native = dict(stage="z4", aexp=.2, proper_radii_kpc=radii, models={
            m: dict(rings=[dict(radius_kpc=r, vc_kms=45. + r, vphi_kms=-(40. + r))
                           for r in radii])
            for m in ("l", "q")
        })
        projected = dict(stage="z4", status="evaluated", map_edges_proper_kpc=[-4., 0., 4.],
                         common_streaming_rings=[
                             dict(radius_kpc=r, inclinations=[dict(
                                 inclination_deg=60, projected_speed_kms={
                                     m: dict(min=36., median=40., max=44.) for m in ("l", "q")})])
                             for r in (.5, 2., 4.)],
                         models={m: dict(mass_maps=dict(stars=np.diag([11., 9.]),
                                                        cool_hydrogen=np.diag([30., 40.])))
                                 for m in ("l", "q")})
        _, gravity, streaming, fit = rotation_curves(native, projected, "l")
        self.assertTrue(np.isnan(gravity[1]) and np.isnan(streaming[1]) and np.isnan(fit[:, 1]).all())
        with TemporaryDirectory() as temp:
            archive = Path(temp) / "surface_mass.npz"
            output = Path(temp) / "galaxy_pair.pdf"
            surface_archive(archive, projected)
            with np.load(archive, allow_pickle=False) as maps:
                self.assertEqual(maps["l_stars_msun"].sum(), 20.)
                self.assertEqual(maps["q_cool_hydrogen_msun"].sum(), 70.)
                render(native, projected, maps, output)
            self.assertTrue(output.read_bytes().startswith(b"%PDF-"))


if __name__ == "__main__":
    unittest.main()
