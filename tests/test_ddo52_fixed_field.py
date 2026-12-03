"""Small synthetic geometry and force checks for the prospective DDO 52 comparison."""

from pathlib import Path
import json
import sys
import tempfile
import unittest
from unittest.mock import patch

import h5py
import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"provenance/tools"))
from ddo52_fixed_field import (KPC_CM, MSUN_G, UNITS_TIME_S, contrast, dc14_dm_v2,
                               density_reference, halo_predictions, integrated_density, ring_accelerations)
from ngc2403_external_halo import DARK_FRACTION, G, H, dm_v2, halo_parameters
import ddo52_fixed_field as field_analysis
from analyze_qumond_spherical_reference import (
    A0_CGS, discrete_phantom_density, fourth_order_force, periodic_poisson, read_uniform_snapshot)


class Ddo52FieldTest(unittest.TestCase):
    def test_prediction_from_snapshot_without_source_logs(self):
        n = 16
        source = dict(box_kpc=32., step_kpc=2., pixels_per_axis=4, unit_length_cm=32*KPC_CM,
                      unit_density_g_cm3=1e-24, exponential_heights_kpc=[0.3, 0.2])
        # Asymmetric inputs and shuffled oct order expose coordinate-order mistakes.
        surface = np.zeros((4, 4, 2))
        surface[1:3, 1:3, 0] = 0.1
        surface[2, 1:3, 1] = 0.07
        step = source["step_kpc"]/source["box_kpc"]
        unit_mass = source["unit_length_cm"]**3 * source["unit_density_g_cm3"] / MSUN_G
        masses = surface.sum(axis=(0, 1)) * step**2 * unit_mass
        meta = dict(source=source, stars=dict(mass_msun=masses[0]), geometry=dict(last_ring_kpc=5.4),
                    gas={w: dict(gas_mass_with_helium_msun=masses[1]) for w in field_analysis.REDUCTIONS})
        parents = np.indices((n//2,)*3).reshape(3, -1).T
        parents = np.random.default_rng(31).permutation(parents)
        child = np.arange(8)
        xyz = 2*parents[:, None, :] + np.column_stack((child%2, child//2%2, child//4))
        idx = tuple(xyz[..., axis] for axis in range(3))
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            light = root/"light.json"
            light.write_text(json.dumps(dict(ring_centers_arcsec=list(range(9, 109, 9)), kpc_per_arcsec=0.05,
                mass_Msun_ML05=dict(measured_inner_plus_outer_exponential=float(masses[0])))))
            for w in field_analysis.REDUCTIONS:
                for model in field_analysis.MODELS:
                    case = root/w/model
                    out = case/"output_00001"
                    out.mkdir(parents=True)
                    with (case/"disc_map_code.dat").open("w") as f:
                        f.write(f"LAGRAMSES_DISC_MAP_V1\n4 {step}\n")
                        np.savetxt(f, surface.reshape(-1, 2))
                    (out/"info_00001.txt").write_text(f"unit_l = {source['unit_length_cm']}\n"
                        f"unit_d = {source['unit_density_g_cm3']}\nunit_t = {UNITS_TIME_S}\n")
                    density = density_reference(case/"disc_map_code.dat", source, n, masses)
                    phi = periodic_poisson(density, 1/n)
                    if model == "qumond":
                        a0 = A0_CGS * UNITS_TIME_S**2 / source["unit_length_cm"]
                        phantom = discrete_phantom_density(fourth_order_force(phi, 1/n), 1/n, a0)
                        phi = periodic_poisson(density + phantom, 1/n)
                    snapshot = out/"data_00001.h5"
                    with h5py.File(snapshot, "w") as f:
                        f.create_group("header").attrs.update(levelmin=4, nlevelmax=4, boxlen=1.)
                        amr, grav = f.create_group("amr/level_4"), f.create_group("gravity/level_4")
                        amr["son_flag"] = np.zeros(8*len(parents))
                        for axis, force in enumerate(fourth_order_force(phi, 1/n)):
                            amr[f"xg_{axis+1}"] = (2*parents[:, axis]+1)/n
                            grav[f"f_{axis+1}"] = force[idx].ravel()
                        grav["phi"] = phi[idx].ravel() + (0.02 if model == "qumond" else -0.01)
            # Existing force-reader users still receive coordinates in Cartesian order.
            f, coords, _, _ = read_uniform_snapshot(snapshot)
            np.testing.assert_allclose(f, fourth_order_force(phi, 1/n))
            np.testing.assert_allclose(coords[..., 1], np.broadcast_to((np.arange(n)[None,:,None]+.5)/n,(n,n,n)))
            with patch.object(field_analysis, "LIGHT", light), patch.object(field_analysis, "LEVEL", 4):
                field_analysis.predictions(root, meta)
                checks = json.loads((root/"field_checks.json").read_text())
                for w in field_analysis.REDUCTIONS:
                    self.assertEqual(checks[f"{w}/qumond"]["phantom_poisson_source"]["cells"], n**3)
                    self.assertLess(checks[f"{w}/newtonian"]["baryon_poisson_source"]["relative_l2"], 1e-10)
                # A Nyquist error in the saved potential is invisible to the centred force.
                with h5py.File(snapshot, "r+") as f:
                    f["gravity/level_4/phi"][:] += (1e-4 * (-1.)**idx[0]).ravel()
                with self.assertRaisesRegex(ValueError, "Poisson source mismatch"):
                    field_analysis.predictions(root, meta)

    def test_feedback_profile_radius_mass_and_density(self):
        # A synthetic stellar mass and collisionless halo. No target files are read.
        stellar = 2e8
        m200, r200, c200 = halo_parameters(stellar, 0., 0.)
        radius = np.array([1.5, 3., 6., 12.])
        v2, profile = dc14_dm_v2(radius, stellar, m200, r200, c200)
        vir = profile["dc14_r92p8c_kpc"]
        mass = profile["dc14_mdark_at_r92p8c_msun"]
        self.assertAlmostEqual(mass / (DARK_FRACTION * 92.8 * H**2 * vir**3 / (2 * G)), 1., places=11)
        at_edge, _ = dc14_dm_v2(vir, stellar, m200, r200, c200)
        self.assertAlmostEqual(at_edge / dm_v2(vir, m200, r200, c200), 1., places=11)
        self.assertAlmostEqual(profile["dc14_log_stellar_to_dark_mass"], np.log10(stellar / mass))
        alpha, beta, gamma = (profile["dc14_" + key] for key in ("alpha", "beta", "gamma"))
        scale = profile["dc14_scale_kpc"]
        def density(r):
            x = r / scale
            return x**(-gamma) * (1 + x**alpha)**((gamma - beta) / alpha)
        r2 = profile["dc14_r_minus_two_kpc"]
        epsilon = 1e-5
        slope = np.log(density(r2 * np.exp(epsilon)) / density(r2 * np.exp(-epsilon))) / (2 * epsilon)
        self.assertAlmostEqual(slope, -2, places=8)
        def mass_integral(r):
            return quad(lambda x: x**2 * density(x), 0, r, epsabs=0, epsrel=1e-11)[0]
        expected = [G * mass * mass_integral(r) / (r * mass_integral(vir)) for r in radius]
        np.testing.assert_allclose(v2, expected, rtol=2e-10)
        x = np.array([0.01, 1., 25.])
        np.testing.assert_allclose(integrated_density(x, 1, 3, 1), np.log1p(x) - x/(1+x), rtol=1e-10)
        with self.assertRaisesRegex(ValueError, "outside DC14 calibration"):
            dc14_dm_v2(radius, 1e4, m200, r200, c200)

    def test_two_halo_predictions_share_the_signed_baryonic_field(self):
        radius = np.array([1.5, 3., 6.])
        primary = [0, 1, 2]
        baryons = np.array([-1e-12, 4e-12, 2e-12])
        nominal, scenarios, _ = halo_predictions(radius, primary, 2e8, baryons, "synthetic")
        dark_only, _, _ = halo_predictions(radius, primary, 2e8, np.zeros(3), "synthetic")
        self.assertEqual(len(scenarios), 9)
        for name, full in nominal.items():
            np.testing.assert_allclose(full - dark_only[name], baryons, atol=1e-25)
        row, = [s for s in scenarios if s["stellar_offset_dex"] == s["concentration_offset_dex"] == 0]
        for name, key in (("nfw_plus_baryons", "primary_contrast_dex"),
                          ("dc14_plus_baryons", "dc14_primary_contrast_dex")):
            self.assertAlmostEqual(row[key], contrast(radius, nominal[name]), places=13)
        _, unresolved, _ = halo_predictions(np.array([0.1, 3., 6.]), primary, 2e8, baryons, "synthetic")
        for scenario in unresolved:
            self.assertFalse(scenario["dc14_primary_within_fit_radius"])
            self.assertIsNone(scenario["dc14_primary_contrast_dex"])
            self.assertIsNotNone(scenario["primary_contrast_dex"])

    def test_surface_mass_placement_and_vertical_integral(self):
        # The stellar source occupies the upper-left pixel, gas the lower right.
        source = dict(box_kpc=1., step_kpc=.25, pixels_per_axis=2, unit_length_cm=1.,
                      unit_density_g_cm3=MSUN_G, exponential_heights_kpc=[.1, .05])
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"disc_map_code.dat"
            path.write_text("LAGRAMSES_DISC_MAP_V1\n2 .25\n0 0\n0 3\n2 0\n0 0\n")
            for n in (4, 8):
                rho = density_reference(path, source, n, [2/16, 3/16])
                dx = 1/n
                got = rho.sum(axis=2)*dx
                want = np.zeros((n,n))
                lo, mid, hi = n//4, n//2, 3*n//4
                want[lo:mid,mid:hi] = 2*(-np.expm1(-.5/.1))
                want[mid:hi,lo:mid] = 3*(-np.expm1(-.5/.05))
                np.testing.assert_allclose(got, want, atol=1e-13)
                np.testing.assert_allclose(rho, rho[:,:,::-1])

    def test_signed_midplane_forces_and_curvature(self):
        n = 32
        x = (np.arange(n)+.5)/n - .5
        force = np.zeros((3,n,n,n))
        force[0] = -x[:,None,None] - .5*x[None,:,None]
        force[1] = -x[None,:,None] + .5*x[:,None,None]
        radius = np.array([.1,.2,.3])
        # 1 kpc box, inward force R and positive tangential force 0.5R.
        source = dict(unit_length_cm=KPC_CM)
        unit = KPC_CM/(100*UNITS_TIME_S**2)
        radial, std, tangent = ring_accelerations(force, radius, source)
        np.testing.assert_allclose(radial/unit, np.tile(radius, (3, 1)), rtol=1e-13)
        np.testing.assert_allclose(std/unit, 0, atol=1e-13)
        np.testing.assert_allclose(tangent/unit, radius/2, rtol=1e-13)
        radial = radial[0]
        self.assertAlmostEqual(contrast(radius, radial), 0., places=13)
        radial[1] *= 2
        self.assertAlmostEqual(contrast(radius, radial), np.log10(2.), places=13)
        radial[1] = 0.
        self.assertIsNone(contrast(radius, radial))


if __name__ == "__main__":
    unittest.main()
