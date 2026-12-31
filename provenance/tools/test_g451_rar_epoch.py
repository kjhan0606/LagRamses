"""Check the G451 tracer selection and particle inventory on small inputs."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np

from g451_rar_epoch import paired_epoch, particle_counts
from rar_zoom_gas_rotation import gas_rings
from test_g451_rar import fixture


class EpochTest(unittest.TestCase):
    def test_gas_tracer_controls_association_selection(self):
        with TemporaryDirectory() as temp:
            paths = {m: Path(temp)/(m+".h5") for m in ("l","q")}
            for m, path in paths.items():
                q = m=="q"
                fixture(path,q)
                with h5py.File(path,"r+") as f:
                    gas = f["hydro/level_5"]
                    gas["uold_19" if q else "uold_18"] = gas["uold_1"][:]*(.3 if q else .8)
            state = dict(stage="test", models={m:dict(aexp=1., active_stars=4) for m in paths})
            args = dict(radii=(2.4,3.4,4.4), size=16)
            first = paired_epoch(paths,state,**args)
            self.assertEqual(first["models"]["l"]["status"],"stellar_frame")
            self.assertEqual(first["models"]["q"]["status"],"no_stellar_frame_in_g451_tracer")
            self.assertFalse(first["common_streaming_rings"])
            with h5py.File(paths["q"],"r+") as f:
                gas = f["hydro/level_5"]
                gas["uold_19"][:] = .8*gas["uold_1"][:]
            both = paired_epoch(paths,state,**args)
            self.assertEqual(both["models"]["l"]["selected"]["first_star_id"],1)
            self.assertEqual(both["models"]["q"]["selected"]["first_star_id"],11)
            for m, finest in (("l", 1), ("q", 0)):
                counts = both["models"][m]["particle_aperture"]
                self.assertEqual(counts["positive_mass_stars"],4)
                self.assertEqual(counts["finest_mass_dark_matter_particles"],finest)
                self.assertNotIn("reaches_reference_particle_count",counts)
            self.assertNotIn("meets_reference_particle_count",both)
            self.assertEqual(len(both["common_streaming_rings"]),3)
            for model in paths:
                ring = both["models"][model]["rings"][0]
                tagged = ring["gas_tracer"]["tagged"]
                self.assertAlmostEqual(tagged["sampled_density_fraction"], .8)
                self.assertAlmostEqual(tagged["mean_vphi_km_s"], ring["vphi_kms"])
            self.assertAlmostEqual(both["common_streaming_rings"][0]["q_minus_l_dex"]["rotation"]["fine"],
                                   np.log10(4.))

    def test_tracer_moments_partition_the_same_azimuthal_samples(self):
        rho = np.arange(1., 5.)
        radial = np.array([[1.,0.,0.], [0.,1.,0.], [-1.,0.,0.], [0.,-1.,0.]])
        normal = np.array([0.,0.,1.])
        tangent = np.cross(normal, radial)
        azimuthal = np.array([0., 2., 4., 8.])
        vr = np.array([2., 1., -1., 0.])
        velocity = radial * vr[:, None] + tangent * azimuthal[:, None]
        gas = (np.tile(rho, 3), np.tile(velocity, (3, 1)), np.ones(12), 5./3.)
        tracer = np.array([[.5, 0., 1.5, 0.], np.zeros(4), rho])
        args = (gas, 1., np.zeros(3), np.arange(1., 4.), radial, tangent, normal, np.ones((1, 3, 4)))
        mixed, untagged_only, tagged_only = gas_rings(*args, tracer_density=tracer)
        components = mixed["gas_tracer"]
        tag, rest = components["tagged"], components["untagged"]
        self.assertAlmostEqual(tag["sampled_density_fraction"], .2)
        self.assertAlmostEqual(tag["mean_vphi_km_s"], 3.)
        self.assertAlmostEqual(tag["rms_vr_km_s"], np.sqrt(1.75))
        self.assertAlmostEqual(rest["mean_vphi_km_s"], 5.25)
        self.assertAlmostEqual(sum(row["sampled_density_fraction"] * row["mean_vphi_km_s"]
                                   for row in components.values()), mixed["mean_vphi_km_s"])
        self.assertIsNone(untagged_only["gas_tracer"]["tagged"]["mean_vphi_km_s"])
        self.assertIsNone(tagged_only["gas_tracer"]["untagged"]["mean_vphi_km_s"])
        with self.assertRaisesRegex(ValueError, "physical density range"):
            gas_rings(*args, tracer_density=tracer * 2)

    def test_inner_grid_recovers_source_resolution_but_respects_native_cells(self):
        with TemporaryDirectory() as temp:
            paths = {m: Path(temp)/(m+".h5") for m in ("l","q")}
            for m, path in paths.items():
                q = m=="q"
                fixture(path,q,level=6,refined=True,pressure_curvature=.25)
                with h5py.File(path,"r+") as f:
                    gas = f["hydro/level_6"]
                    gas["uold_19" if q else "uold_18"] = .8*gas["uold_1"][:]
            state = dict(stage="test", models={m:dict(aexp=1., active_stars=4) for m in paths})
            result = paired_epoch(paths,state,radii=(1.4,2.4,3.4,4.4,8.,10.),size=16)
            self.assertAlmostEqual(result["grid"]["base_cell_kpc"],2.)
            self.assertAlmostEqual(result["grid"]["inner"]["base_cell_kpc"],1.)
            self.assertEqual(result["grid"]["inner"]["adopted_radii_kpc"],[1.4,2.4,3.4])
            for row in result["models"].values():
                unresolved, inner, join = (row["rings"][i] for i in (0,1,3))
                self.assertIn("fewer_than_two_cells_per_radius",unresolved["flags"])
                self.assertEqual(inner["source_window"],"inner")
                self.assertIn("fewer_than_two_cells_per_radius",inner["full_source_reference"]["flags"])
                self.assertNotIn("fewer_than_two_cells_per_radius",inner["flags"])
                self.assertEqual(inner["radial_momentum"]["radial_stencil"]["radii_kpc"],
                                 [1.4,2.4,3.4])
                self.assertEqual(join["source_window"],"full")
                self.assertEqual(row["source_window_overlap"][0]["full"]["g_bar"],join["g_bar"])
                self.assertGreater(row["source_window_overlap"][0]["inner"]["g_bar"]["fine"],0.)
                key = "fixed_source_qumond_acceleration_m_s2"
                self.assertEqual(row["source_window_overlap"][0]["full"][key], join[key])
                self.assertNotEqual(inner[key], inner["full_source_reference"][key])
            common = {r["radius_kpc"]:r for r in result["common_streaming_rings"]}
            self.assertNotIn(1.4,common)
            self.assertEqual(common[2.4]["source_window"],"inner")
            self.assertEqual(common[4.4]["source_window"],"full")
            self.assertAlmostEqual(common[2.4]["q_minus_l_dex"]["rotation"]["fine"],np.log10(4.))
            self.assertAlmostEqual(common[2.4]["gravity_decomposition_dex"]["fine"]["native_difference"],
                                   np.log10(3.))

    def test_periodic_particle_aperture(self):
        with TemporaryDirectory() as temp:
            path = Path(temp)/"particles.h5"
            with h5py.File(path,"w") as f:
                p = f.create_group("particles")
                p.attrs["npart_total"] = 7
                p["ptypep"] = [1,0,0,0,1,2,0]
                p["mass"] = [1.,2.,8.,2.,0.,1.,32.]
                p["x_1"] = [.01,.96,.96,.90,.98,.98,.98]
                p["x_2"] = [.5,.5,.5,.5,.5,.5,.5]
                p["x_3"] = [.5,.5,.5,.5,.5,.5,.57]
            count = particle_counts(path,[.98,.5,.5],100.,5.)
            self.assertEqual(count["positive_mass_stars"],1)
            self.assertEqual(count["dark_matter_particles"],2)
            self.assertEqual(count["finest_mass_dark_matter_particles"],1)
            self.assertEqual(count["radius_proper_kpc"],5.)
            self.assertEqual(count["finest_dark_matter_particle_mass_code"],2.)
            self.assertNotIn("resolved_particle_count",count)


if __name__=="__main__":
    unittest.main()
