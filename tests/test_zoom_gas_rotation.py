"""Gas ring checks on analytic velocities and miniature RAMSES snapshots."""
import json
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from test_rar_zoom_force_convergence import write_snapshot, measure, M_PER_KPC
from rar_zoom_gas_rotation import gas_rings


class Rotation(unittest.TestCase):
    def test_nonuniform_radii_and_weighted_streams(self):
        r = np.array([.5, 2., 3.])
        radial = np.array([[1,0,0],[0,1,0],[-1,0,0],[0,-1,0]])
        normal = np.array([0,0,1])
        tangent = np.cross(normal, radial)
        rho = np.tile([1.,3.,1.,3.], (1,3,1))
        vt = np.array([8.,12.,8.,12.])
        velocity = np.tile(vt[:,None]*tangent - 3.*radial + 5.*normal, (1,3,1,1))
        # <P> = 100 - R^2 and <rho> = 2. The expected support is R^2.
        pressure = np.broadcast_to(100.-r[None,:,None]**2, rho.shape)
        inward = np.broadcast_to(((124.+r**2)*1.e6/(r*M_PER_KPC))[None,:,None], rho.shape)
        rows = gas_rings((rho, velocity, pressure, 5./3), 1., [0.]*3, r, radial, tangent, normal, inward)
        self.assertIsNone(rows[0]["thermal_support_km2_s2"])
        self.assertIsNone(rows[-1]["thermal_support_km2_s2"])
        mid = rows[1]
        self.assertAlmostEqual(mid["mean_vphi_km_s"], 11.)
        self.assertAlmostEqual(mid["mean_vr_km_s"], -3.)
        self.assertAlmostEqual(mid["mean_vz_km_s"], 5.)
        self.assertAlmostEqual(mid["variance_vphi_km2_s2"], 3.)
        self.assertAlmostEqual(mid["gravity_minus_rotation_squared_km2_s2"], 7.)
        self.assertAlmostEqual(mid["thermal_support_km2_s2"], 4.)
        self.assertAlmostEqual(mid["remaining_after_thermal_and_azimuthal_variance_km2_s2"], 0.)

        self.assertAlmostEqual(mid["radial_flux_term_km2_s2"], -9.)
        self.assertIsNone(mid["vertical_flux_term_km2_s2"])
        self.assertIsNone(mid["spatial_balance_v2_km2_s2"])

    def test_conservative_transport_and_curvature(self):
        from rar_zoom_gas_rotation import gas_bends
        r = np.array([.5, 1., 2., 3.5, 5.])
        z = np.array([.7, -.2, 0.])
        radial = np.array([[1,0,0],[0,1,0],[-1,0,0],[0,-1,0]])
        normal = np.array([0,0,1])
        tangent = np.cross(normal, radial)
        # Opposing streams have zero mean vr and vz, yet nonzero momentum flux.
        sign = np.array([1., -1., 1., -1.])
        rho = np.broadcast_to(r[None,:,None], (3,5,4))
        vr = 2.*sign
        vz = (z+z**2)[:,None,None]*sign
        v = 10.*tangent + vr[:,None]*radial + vz[...,None]*normal
        v = np.broadcast_to(v, (*rho.shape,3))
        # D_R = -d(4 R^2)/dR / R, D_z = -2 R at z=0.
        inward = np.broadcast_to(((92.-2*r)*1.e6/(r*M_PER_KPC))[None,:,None], rho.shape)
        args = ((rho, v, np.ones_like(rho), 5./3), 1., [0.]*3, r, radial, tangent, normal, inward)
        rows = gas_rings(*args, heights=z)
        with self.assertRaisesRegex(ValueError, "height"):
            gas_rings(*args, heights=[0., 0., 1.])
        self.assertIsNone(rows[2]["vertical_flux_term_km2_s2"])
        for radius, row in zip(r[1:-1], rows[-4:-1], strict=True):
            self.assertAlmostEqual(row["mean_vr_km_s"], 0.)
            self.assertAlmostEqual(row["mean_vz_km_s"], 0.)
            self.assertAlmostEqual(row["radial_flux_term_km2_s2"], -8.)
            self.assertAlmostEqual(row["vertical_flux_term_km2_s2"], -2*radius)
            self.assertAlmostEqual(row["gravity_minus_spatial_balance_km2_s2"], 0.)
        rings = [dict(height_physical_kpc=0., radius_physical_kpc=x, gas=row,
                      azimuths_in_center_leaf=0) for x,row in zip(r,rows[-5:])]
        bends = gas_bends(rings)
        self.assertEqual(bends[0]["spatial_status"], "missing_gradient")
        self.assertAlmostEqual(bends[1]["spatial_minus_gravity_dex"], 0.)
        self.assertEqual(bends[0]["gas_budget"]["status"], "missing_terms")
        budget = bends[1]["gas_budget"]
        self.assertEqual(budget["status"],"measured")
        self.assertAlmostEqual(sum(budget["contributions_dex"].values()),bends[1]["streaming_minus_gravity_dex"])
        self.assertAlmostEqual(budget["contributions_dex"]["unclosed"],0.)
        self.assertNotEqual(budget["contributions_dex"]["vertical_flux"],0.)
        self.assertGreater(abs(bends[1]["streaming_minus_gravity_dex"]), 1.e-4)
        rings[2]["gas"]["spatial_balance_v2_km2_s2"] = -1.
        self.assertEqual(gas_bends(rings)[1]["spatial_status"], "nonpositive_balance")

    def test_hdf5_frame_and_invalid_states(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"gas.h5"
            write_snapshot(path, 4, 1.)
            def read(bulk, radii=(1., 2., 3.)):
                return measure(path, radii, [0., .25], [.5]*3, [1,2,3], 16,
                               ideal_gas_systemic_kms=bulk)
            for v in (np.array([0.,0.,0.]), np.array([12.,-8.,4.])):
                with h5py.File(path, "a") as h:
                    h["header"].attrs["gamma"] = 5./3
                    group = h.require_group("hydro/level_4")
                    for j, value in enumerate([2., *(2*v), 6.+v@v], 1):
                        group.require_dataset(f"uold_{j}", shape=(4096,), dtype="f8")[:] = value
                report = read(v*.8)
                json.dumps(report, allow_nan=False)
                self.assertEqual(len(report["rings"]), 6)
                bend, = report["midplane_gas_bends"]
                self.assertEqual(bend["radial_support"], report["radial_support"][0])
                self.assertEqual(bend["radial_support"]["height_kpc"], 0.)
                for row in report["rings"]:
                    gas = row["gas"]
                    self.assertAlmostEqual(gas["mean_pressure_over_mean_density_km2_s2"], 1.28)
                    self.assertAlmostEqual(gas["mean_vphi_km_s"], 0.)
                    self.assertAlmostEqual(gas["rms_vr_km_s"], 0.)
            vertical = measure(path, [1.,2.,3.], [.75,0.,-.75], [.5]*3, [0,0,1], 16,
                               ideal_gas_systemic_kms=v*.8)
            mid = vertical["rings"][4]["gas"]
            self.assertEqual(mid["vertical_stencil"]["heights_kpc"], [-.75,0.,.75])
            self.assertEqual(mid["vertical_stencil"]["azimuths_with_three_distinct_leaves"], 16)
            self.assertAlmostEqual(mid["vertical_flux_term_km2_s2"], 0.)
            json.dumps(vertical, allow_nan=False)
            with self.assertRaisesRegex(ValueError, "increasing"):
                read(v, (1.,2.,2.))
            with h5py.File(path, "a") as h:
                h["hydro/level_4/uold_5"][:] = 1.
            with self.assertRaisesRegex(ValueError, "thermal pressure"):
                read(v)
            with h5py.File(path, "a") as h:
                h["header"].attrs["cosmic_ray_values"] = np.ones(6)
            with self.assertRaisesRegex(ValueError, "extra energy"):
                read(v)

    def test_local_feature_and_reversal(self):
        from rar_zoom_gas_rotation import gas_bends
        rows = [dict(height_physical_kpc=0., radius_physical_kpc=r, azimuths_in_center_leaf=0,
                     gas=dict(gravity_v2_km2_s2=100., mean_vphi_km_s=v))
                for r, v in zip([1., 2., 5.], [-10., -9., -10.])]
        row, = gas_bends(rows)
        self.assertAlmostEqual(row["gravity_dex"], 0.)
        self.assertAlmostEqual(row["streaming_minus_gravity_dex"], 2*np.log10(.9))
        rows[1]["gas"]["mean_vphi_km_s"] = 9.
        self.assertEqual(gas_bends(rows)[0]["status"], "zero_or_reversing_rotation")

    def test_signed_support_and_sampling(self):
        from rar_zoom_gas_rotation import gas_bends
        rows = []
        for r,g in zip((1.,2.,4.),(100.,400.,100.)):
            gas = dict(gravity_v2_km2_s2=g, mean_vphi_km_s=-10.,variance_vphi_km2_s2=5.,
                       thermal_support_km2_s2=30.,radial_flux_term_km2_s2=-35.,
                       vertical_flux_term_km2_s2=0.,gravity_minus_spatial_balance_km2_s2=g-100.)
            rows.append(dict(height_physical_kpc=0.,radius_physical_kpc=r,gas=gas,azimuths_in_center_leaf=0,
                             inward_force_median_m_s2=100.e6/(M_PER_KPC*r)))
        report = gas_bends(rows)[0]["gas_budget"]
        self.assertAlmostEqual(report["ring_contributions_dex"]["thermal"][0],-.3/np.log(10))
        self.assertAlmostEqual(report["ring_contributions_dex"]["thermal"][1],-.1*np.log10(4))
        self.assertAlmostEqual(report["contributions_dex"]["unclosed"],-np.log10(4))
        self.assertAlmostEqual(report["weighted_minus_median_dex"],np.log10(4))
        self.assertAlmostEqual(report["streaming_minus_median_dex"],0.)
        json.dumps(report,allow_nan=False)
        rows[0]["inward_force_median_m_s2"] = -1.
        self.assertNotIn("streaming_minus_median_dex",gas_bends(rows)[0]["gas_budget"])
        rows[0]["gas"]["radial_flux_term_km2_s2"] += 1.
        with self.assertRaisesRegex(ValueError,"do not close"):
            gas_bends(rows)
