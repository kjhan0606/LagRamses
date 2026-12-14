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
