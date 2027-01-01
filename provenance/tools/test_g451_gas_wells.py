"""Analytic force fields and small AMR examples, with no production files."""
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from g451_gas_wells import N, assess, barrier, catalogue, lattice, links, measure_patch, peaks
from g451_well_history import accumulate, domain, load


class Confinement(unittest.TestCase):
    def test_minimum_path_including_diagonal(self):
        potential = np.full((7,)*3, 40.)
        potential[3,3,3] = -2.
        potential[2,4,4] = 5.
        potential[1,5,4] = 3.
        potential[0,4,5] = 1.
        self.assertEqual(barrier(potential), 5.)
        potential[2,4,4] = 0.
        self.assertEqual(barrier(potential), 3.)
        self.assertEqual(barrier(np.ones((5,)*3)), 1.)
        with self.assertRaises(ValueError):
            barrier(np.ones((4,)*3))

    def test_free_fall_and_hot_gas(self):
        xyz, d2, _ = lattice(8)
        rho = np.ones_like(d2)
        zero = np.zeros_like(d2)
        vel = -.2*xyz
        def check(thermal, boost, frame):
            return assess(rho, vel+boost, thermal*rho, zero, .5*d2-xyz@frame + 40.,
                          -xyz+frame, 1., .2, .01)
        cold = check(.1, 0., np.zeros(3))
        self.assertTrue(cold["qualifies"])
        self.assertEqual(cold["barrier_peculiar_km2_s2"], 32.)
        self.assertAlmostEqual(cold["core_dilation_over_H"], 0.)
        moving = check(.1, [4., -8., 5.], np.array([1., 2., -1.]))
        for key in ("barrier_proper_km2_s2", "centre_margin_km2_s2", "core_mass_fraction"):
            self.assertAlmostEqual(moving[key], cold[key])
        self.assertFalse(check(40., 0., np.zeros(3))["qualifies"])
        self.assertFalse(assess(rho, np.zeros_like(xyz), .1*rho, zero, .5*d2, -xyz,
                                1., .2, -2.)["qualifies"])

    def test_no_confinement_from_uniform_background(self):
        xyz, d2, _ = lattice(8)
        rho = np.ones_like(d2)
        case = assess(rho, xyz*0, .01*rho, 0*rho, 0*rho, xyz*0, 1., 1., .5)
        self.assertEqual(case["barrier_peculiar_km2_s2"], 0.)
        self.assertEqual(case["barrier_proper_km2_s2"], 16.)
        self.assertEqual(case["core_dilation_over_H"], 1.)
        self.assertFalse(case["qualifies"])

    def test_saddle_with_one_open_axis(self):
        xyz, d2, _ = lattice(8)
        phi = d2 - 2*xyz[..., 2]**2
        case = assess(1+0*d2, xyz*0, .01+0*d2, 0*d2, phi, -2*xyz*[1,1,-1], 1., 1., .5)
        self.assertEqual(case["barrier_peculiar_km2_s2"], 0.)
        self.assertFalse(case["qualifies"])

    def test_off_centre_substructure_in_deeper_well(self):
        xyz, d2, _ = lattice(8)
        rho = 1+0*d2
        phi = .5*d2
        # Outside the core a second, deeper minimum shares the same basin.
        phi[12,8,8] = -1.
        acceleration = -np.stack(np.gradient(phi), axis=-1)
        case = assess(rho, xyz*0, .01*rho, 0*d2, phi, acceleration, 1., .1, .01)
        self.assertEqual(case["core_mass_fraction"], 1.)
        self.assertEqual(case["well_offsets_cells"], [4., 4.])
        self.assertFalse(case["qualifies"])

    def test_amr_restriction_and_dispersion(self):
        cube = np.zeros((5,5,5,11))
        gas = np.tile([2., 2., 0., 0., 4.], (8,1))
        gas[::2, 1] *= -1
        force = np.tile([.1, 0., 0., 0.], (8,1))
        accumulate(cube, np.zeros((8,3), int), 13, gas, force)
        np.testing.assert_allclose(cube[0,0,0], [2,0,0,0,3,1,.1,0,0,0,1])
        cube[:] = cube[0,0,0]
        result = measure_patch(cube, dict(velocity_unit_kms=2., box_kpc=N, H_kms_kpc=1.,
                                          background_inward_m_s2_kpc=0.))
        self.assertAlmostEqual(result["centre_kinetic_km2_s2"], 2.)
        self.assertAlmostEqual(result["centre_enthalpy_km2_s2"], 10.)
        gas[:, 4] = 0.
        with self.assertRaises(ValueError):
            accumulate(cube, np.zeros((8,3), int), 13, gas, force)

    def test_coverage_and_plateau(self):
        xyz, d2, _ = lattice(12)
        cube = np.zeros(d2.shape + (11,))
        cube[..., 0] = 1.+np.exp(-d2/6)
        cube[..., 4] = .05
        cube[..., 6] = .5*d2
        cube[..., 7:10] = -xyz
        cube[..., 10] = 1
        meta = dict(velocity_unit_kms=1., box_kpc=N, H_kms_kpc=.1, background_inward_m_s2_kpc=0.,
                    omega_m=1., omega_b=1.)
        trace = np.ones_like(d2, dtype=bool)
        result = catalogue(cube, np.zeros(3,int), trace, meta)
        self.assertEqual(result["counts"]["candidate"], 1)
        cube[1, 12, 12, 10] = 0.
        self.assertEqual(catalogue(cube, np.zeros(3,int), trace, meta)["counts"]["insufficient_coverage"], 1)
        self.assertFalse(peaks(2+0*d2, trace, trace)[0])
        with self.assertRaises(ValueError):
            domain(np.array([[4,4,4],[4,4,4]]))

    def test_matching_periodic_drift_and_epoch_spacing(self):
        def catalog(a, sites, sync=True, velocity=0.):
            return dict(meta=dict(aexp=a, h0=70., omega_m=.3, omega_l=.7, omega_k=0.,
                                  model="q", box_kpc=a*30000, synchronized=sync),
                        peaks=[dict(status="candidate", cell_xyz=[x, 3, 4],
                                    radii=[dict(bulk_peculiar_kms=[velocity,0.,0.])]) for x in sites])
        a = catalog(.02, [4095])
        b = catalog(.025, [1])
        self.assertTrue(links(a, b)["eligible_for_persistence"])
        self.assertFalse(links(a, catalog(.025, [1, 2]))["eligible_for_persistence"])
        self.assertFalse(links(a, catalog(.025, []))["eligible_for_persistence"])
        self.assertFalse(links(a, catalog(.025, [1], False))["eligible_for_persistence"])
        self.assertFalse(links(a, catalog(.03, [1]))["eligible_for_persistence"])
        v = 10/links(a, b)["half_drift_cells_per_kms"]
        self.assertTrue(links(catalog(.02,[0],velocity=v),catalog(.025,[20],velocity=v))["eligible_for_persistence"])
        with self.assertRaises(ValueError):
            links(a, b, simultaneous=True)
        self.assertFalse(links(a, a, simultaneous=True)["eligible_for_persistence"])

    def test_hdf5_leaf_layout_and_sync(self):
        import json
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            out = run/"output_00001"
            out.mkdir()
            file = out/"data_00001.h5"
            (run/"effective.nml").write_text(" gamma=1.666666666666667d0\n")
            (out/"info_00001.txt").write_text(
                "aexp=.02\nH0=67.36\nomega_m=.0493017\nomega_l=.9506983\nomega_k=0.\nnstep_coarse=5\n"
                "unit_l=1.25e24\nunit_d=1.e-24\nunit_t=1.e14\n")
            with h5py.File(file, "w") as f:
                h = f.create_group("header").attrs
                h.update(dict(aexp=.02, h0=67.36, omega_m=.0493017, omega_b=.0493017,
                              nstep_coarse=5, boxlen=1, boxlen_ini=25., levelmin=8, nlevelmax=20,
                              nboundary=0, qumond_force_enabled=1, qumond_sync_schema=2,
                              qumond_source_mode=127, qumond_source_generation=5))
                f["amr/level_12/son_flag"] = np.zeros(8)
                for axis, index in enumerate((10,11,12), 1):
                    f[f"amr/level_12/xg_{axis}"] = [(index+.5)/2048]
                    f[f"gravity/level_12/f_{axis}"] = axis*np.ones(8)
                f["gravity/level_12/phi"] = np.arange(8)
                for j, value in enumerate((2.,1.,0.,0.,4.),1):
                    f[f"hydro/level_12/uold_{j}"] = value*np.ones(8)
            (run/"summary.json").write_text(json.dumps(dict(model="q", checkpoint_bytes=file.stat().st_size,
                aexp=.02, step=5, active_stars=0, cumulative_births=0, sinks=0)))
            origin = np.array([20,22,24])
            result, _ = load(file,"q",origin,(2,2,2))
            np.testing.assert_array_equal(result[..., 6].ravel(), [0,4,2,6,1,5,3,7])
            np.testing.assert_array_equal(result[..., 10], 1.)
            with h5py.File(file, "r+") as f:
                f["header"].attrs.modify("qumond_source_generation", 4)
            with self.assertRaisesRegex(ValueError, "synchronized"):
                load(file,"q",origin,(2,2,2))


if __name__ == "__main__":
    unittest.main()
