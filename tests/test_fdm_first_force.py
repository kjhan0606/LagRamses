"""Exercise signed source weights with analytic grid eigenmodes."""
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from check_fdm_first_force import check_force
from test_fdm_grafic_phase import stage_fixture


class FirstForceTest(unittest.TestCase):
    def test_two_sources(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            first, _ = stage_fixture(run)
            second = run / "output_00002/data_00002.h5"
            second.parent.mkdir()
            with h5py.File(first, "r+") as src, h5py.File(second, "w") as dst:
                src["header"].attrs["nstep_coarse"] = 0
                src.copy("header", dst)
                src.copy("amr", dst)
                dst["header"].attrs.update(nstep_coarse=1, time=-.99, aexp=.501)
                gravity = dst.create_group("gravity/level_3")
                x, y = [np.repeat(src[f"amr/level_3/xg_{i+1}"][:] * 8 - 1, 8)
                        + (np.arange(512) >> i) % 2 for i in range(2)]
                # q=pi/2 gives Laplacian -2/dx^2 and gradient amplitude 4/(3 dx).
                scale = -.5 * 1.5 * .3125 * .5 / 8**2
                p, q = np.pi * x / 2, np.pi * y / 2
                b, w = scale * (-.0625 * .2), scale * (.125 * .8)
                gravity["phi"] = .125 + b * np.sin(p) + w * np.cos(q)
                gravity["f_1"] = -b * (32/3) * np.cos(p)
                gravity["f_2"] = w * (32/3) * np.sin(q)
                gravity["f_3"] = np.zeros_like(x)
            result = check_force(run)
            for name in ("gas", "wave"):
                self.assertAlmostEqual(result[name + "_force_coefficient"], 1.)
            for field, factor in (("f_1", 0.), ("f_2", 2.), ("f_2", -1.), ("phi", 0.)):
                with h5py.File(second, "r+") as handle:
                    data = handle["gravity/level_3/" + field]
                    original = data[:]
                    data[:] = factor * original
                with self.assertRaisesRegex(ValueError, "gravity solve"):
                    check_force(run)
                with h5py.File(second, "r+") as handle:
                    handle["gravity/level_3/" + field][:] = original

    def test_signed_projection(self):
        from check_fdm_first_force import signed_projection
        from prepare_fdm_signed import gravity_response
        from analyze_qumond_spherical_reference import periodic_poisson, fourth_order_force

        vectors = [[1,0,0], [0,0,8], [2,-3,6]]
        offsets = [.3, -.7, .45]
        a, scale = .02, 3.e-6
        grid = np.indices((32,)*3)
        delta = np.zeros((32,)*3)
        rows = []
        for mode, angle, amplitude in zip(vectors, offsets, [1., -2., 3.]):
            delta += amplitude*scale*np.cos(2*np.pi/32*np.einsum("i,ijkl->jkl", mode, grid)+angle)
            source = -1.5*(100/299792.458)**2*.142/a*amplitude
            rows.append(dict(vector=mode, response_xyz=gravity_response(mode).tolist(),
                             interpolated_sync=source, k2_psi=source*.99))
        info = dict(z=49, curvature_amplitude=scale, vectors=vectors, offsets_rad=offsets, gravity_forecast=rows)
        phi = periodic_poisson(delta, 1/32)*1.5*(.142/.67**2)*a/(4*np.pi)
        force = fourth_order_force(phi, 1/32)
        report = signed_projection(force, info, a)
        self.assertEqual(len(report), 3)
        self.assertLess(max(r["relative_error"] for r in report), 1.e-12)
        info["amplitudes"] = {k:(np.array([1.,-2.,3.])*scale).tolist() for k in ("deltab","deltac")}
        components = np.array([.022,.12])[:,None,None,None,None]*force/.142
        offset = 1.e-6*np.roll(force,1,axis=0)
        components[0] += offset
        components[1] -= offset
        rows = signed_projection(force*1.000002,info,a,components=components)
        for row in rows:
            budget = row["source_budget"]
            gram = np.array(budget["gram_over_total_power"])
            self.assertLess(gram[0,1],0.)
            self.assertAlmostEqual(gram.sum()/row["relative_error"]**2,1.,places=8)
            self.assertAlmostEqual(budget["solver_relative_to_total"],2.e-6,places=12)
        # The total force is unchanged by a compensating transfer between species.
        components[0] += .01*force
        components[1] -= .01*force
        np.testing.assert_allclose(components.sum(axis=0),force,atol=1.e-20)
        with self.assertRaisesRegex(ValueError,"Gas or wave"):
            signed_projection(force,info,a,components=components)
        for wrong in (-force, np.roll(force, 1, axis=2), force[[1,0,2]], 1.01*force):
            with self.assertRaisesRegex(ValueError, "Signed gravity mismatch"):
                signed_projection(wrong, info, a)

    def test_unresolved_count_shift(self):
        from check_fdm_first_force import paired_shift

        def sample(name, change):
            return [dict(density_convention=name,vector=vector,count_minus_sync_xyz=[1.e-8,0.,0.],
                         sine_xyz=[1.+change,0.,0.],cosine_xyz=[0.,0.,0.],predicted_xyz=[1.+change,0.,0.])
                    for vector in ([1,0,0],[0,0,8],[2,-3,6])]
        sync = sample("direct_synchronous",0.)
        count = sample("direct_count",1.e-8)
        self.assertTrue(all(row["status"]=="unresolved" for row in paired_shift(sync,count)))
        count[0]["cosine_xyz"][0] = .01
        with self.assertRaisesRegex(ValueError,"paired force"):
            paired_shift(sync,count)
