"""Synthetic native-format first kick, with two positive kinetic terms."""
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from rational_reference import solve
from verify_bimond_evolution import evolution
from verify_bimond_two_sector import A0_CODE, deposit, interpolate, prepare
from analyze_qumond_spherical_reference import (
    A0_CGS, UNITS_LENGTH_CM, UNITS_DENSITY_CGS, UNITS_TIME_S, periodic_poisson,
)


class FirstKick(unittest.TestCase):
    def test_pair(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            prepare(root, Path(__file__).with_name("source_template.nml"),
                    [("pair8", 3, True, 0)])
            case = root/"pair8"
            initial = np.loadtxt(case/"ic_part")
            x, mass, types = initial[:, :3]+.5, initial[:, 6], initial[:, 7]
            n, dt = 8, .001
            masks = [types == tag for tag in (1, 30)]
            densities = [deposit(x[m], mass[m], n) for m in masks]
            solution = solve(*densities, 1/n, A0_CODE, tol=1.e-11)
            output = case/"output_00001"
            output.mkdir()
            file = output/"data_00001.h5"
            with h5py.File(file, "w") as h:
                header = h.create_group("header").attrs
                header.update(levelmin=3, dtnew=[0., 0., dt], dtold=np.zeros(3),
                              time=dt, bimond_enabled=1, bimond_twin_matter=1,
                              bimond_nr_schema=2, bimond_nr_values=[
                                  A0_CGS, 1, 1, UNITS_LENGTH_CM, UNITS_DENSITY_CGS,
                                  UNITS_TIME_S, 1, 0, 0, 0])
                grid = h.create_group("amr/level_3")
                gravity = h.create_group("gravity/level_3")
                origin = np.indices((n//2,)*3).reshape(3, -1).T * 2
                child = np.indices((2,)*3).reshape(3, -1).T[:, ::-1]
                cells = tuple((origin[:, None]+child).reshape(-1, 3).T)
                gravity["bimond_phi_difference"] = solution.difference_potential[cells]
                total = periodic_poisson(densities[0]+densities[1], 1/n)
                gravity["phi"] = .5*(total+solution.difference_potential)[cells]
                gravity["bimond_phi_twin"] = .5*(total-solution.difference_potential)[cells]
                velocity = np.zeros_like(x)
                for mask, field, prefix, density, name in zip(
                        masks, (solution.ordinary, solution.twin), ("f_", "bimond_f_twin_"),
                        densities, ("ordinary", "twin")):
                    gravity["bimond_rho_"+name] = density[cells]
                    velocity[mask] = .5*dt*interpolate(x[mask], field)
                    for i in range(3):
                        gravity[prefix+str(i+1)] = field[i][cells]
                p = h.create_group("particles")
                p["mass"], p["ptypep"], p["identity"] = mass, types, np.arange(1, len(x)+1)
                for i in range(3):
                    grid[f"xg_{i+1}"] = (origin[:, i]+1)/n
                    p[f"x_{i+1}"] = (x+dt*velocity)[:, i]
                    p[f"v_{i+1}"] = velocity[:, i]
            result = evolution(case, steps=1, rational=True)[0]
            self.assertLess(result["total_momentum_relative"], 1.e-10)
            self.assertGreater(result["transport"]["difference"]["change_max"], 0.)
            summed = result["fields"]["newtonian_sum"]
            for name in ("mesh", "ordinary_sites", "twin_sites"):
                self.assertTrue(summed[name]["resolved"])
                self.assertLess(summed[name]["relative_error"], 1.e-10)
            split = result["density_response"]
            for name in ("ordinary", "twin", "difference"):
                self.assertEqual(split["streaming"][name]["change_max"], 0.)
                self.assertEqual(split["kick_at_fixed_drift_time"][name]["change_max"],
                                 result["transport"][name]["change_max"])
            self.assertLess(result["transport"]["difference"]["error_over_peak"], 1.e-10)
            with h5py.File(file, "r+") as h:
                h["header"].attrs["bimond_nr_schema"] = 1
            with self.assertRaisesRegex(ValueError, "schema"):
                evolution(case, steps=1, rational=True)
            with h5py.File(file, "r+") as h:
                h["header"].attrs["bimond_nr_schema"] = 2
                g = h["gravity/level_3"]
                g["bimond_rho_phantom"] = np.zeros(n**3)
            with self.assertRaisesRegex(ValueError, "phantom"):
                evolution(case, steps=1, rational=True)
            with h5py.File(file, "r+") as h:
                g = h["gravity/level_3"]
                del g["bimond_rho_phantom"]
                g["bimond_f_twin_1"][:] *= -1
            with self.assertRaisesRegex(ValueError, "bimond_f_twin_1"):
                evolution(case, steps=1, rational=True)


class SumResponse(unittest.TestCase):
    def test_cancellation(self):
        from verify_rational_fields import sum_metrics
        x = np.ones(3)
        for amplitude in (0., 1.e-15):
            row = sum_metrics(x, -x+amplitude, amplitude*x)
            self.assertFalse(row["resolved"])
            self.assertIsNone(row["relative_error"])
        # A common perturbation passes each 1e-7 sector check but corrupts the sum.
        with self.assertRaisesRegex(ValueError, "force sum"):
            sum_metrics(x+1.e-9, -x+1.e-4+1.e-9, x*1.e-4)
        with self.assertRaisesRegex(ValueError, "force sum"):
            sum_metrics(x, -x+1.e-9, x*0.)

    def test_stencil_null(self):
        from verify_rational_fields import force_sum, fourth_order_force
        n = 8
        phi = np.cos(2*np.pi*(np.indices((n,)*3)[0]+.5)/n)
        g = fourth_order_force(phi, 1/n)
        x = np.array([[0., .4, .3], [.25, .2, .8]])
        row = force_sum(.3*g, .7*g, phi, x, np.array([1,30]))
        self.assertFalse(row["ordinary_sites"]["resolved"])
        self.assertGreater(row["ordinary_sites"]["stencil_l2"], 1.)
        self.assertTrue(row["twin_sites"]["resolved"])

    def test_same_sites(self):
        from verify_rational_fields import force_sum, fourth_order_force
        n = 8
        phi = np.sin(2*np.pi*np.indices((n,)*3)[0]/n)
        g = fourth_order_force(phi, 1/n)
        twist = np.roll(g, 2, axis=1)
        x = np.array([[.97,.2,.3],[.26,.4,.8]])
        tags = np.array([1,30])
        row = force_sum(.5*g+twist, .5*g-twist, phi, x, tags)
        for name, site in zip(("ordinary_sites","twin_sites"), x):
            expected = np.linalg.norm(interpolate(site[None,:], g))
            self.assertAlmostEqual(row[name]["signal_l2"], expected)
            self.assertLess(row[name]["relative_error"], 1.e-12)


class Transport(unittest.TestCase):
    def test_periodic_crossings(self):
        from verify_rational_fields import check_transport, drift_flux
        n = 8
        x = np.array([[.99, .02, .55], [.0625, .0625, .0625], [.9, .4, .2]])
        dx = np.array([[.31, -.17, .23], [-.25, .25, .25], [.0, .0, .0]])
        mass = np.array([.1, .2, .3])
        types = np.array([1, 30, 30])
        final = (x+dx) % 1.
        flux = drift_flux(x, dx, mass, n)
        np.testing.assert_allclose(flux.sum(axis=(1, 2, 3)), n**4*(mass@dx), atol=1.e-12)
        np.testing.assert_allclose(drift_flux(final, -dx, mass, n), -flux, atol=1.e-12)
        result = check_transport(x, dx, final, mass, types, n)
        self.assertLess(result["difference"]["error_max"], 1.e-12)
        with self.assertRaisesRegex(ValueError, "twin drift"):
            check_transport(x, dx*np.array([[1], [-1], [1]]), final, mass, types, n)

    def test_transverse_product(self):
        from verify_rational_fields import drift_flux
        n = 8
        dx = np.full((1, 3), .25/n)
        flux = drift_flux(np.zeros_like(dx), dx, np.array([1./n**3]), n)
        self.assertAlmostEqual(flux[0, -1, 0, 0], .25*(.625**2+.25**2/12))

    def test_kick_opposes_streaming(self):
        from verify_rational_fields import kick_response
        n = 8
        x = np.array([[.99,.25,.5],[.99,.25,.5]])
        mass = np.full(2, 1./n**3)
        types = np.array([1,30])
        dt, old_dt = .25, .125
        v = np.array([[1.,.5,-.25],[1.,.5,-.25]])
        acceleration = -2*v/(old_dt+dt)
        # Both sectors return to their initial positions despite a large
        # drift across the boundary. The difference source stays zero.
        result = kick_response(x,v,acceleration,dt,old_dt,x,mass,types,n)
        for part in result.values():
            self.assertGreater(part["ordinary"]["change_max"],.1)
            self.assertEqual(part["difference"]["change_max"],0.)
        self.assertAlmostEqual(result["streaming"]["ordinary"]["change_max"],
                               result["kick_at_fixed_drift_time"]["ordinary"]["change_max"])
        acceleration[1] *= -1
        with self.assertRaisesRegex(ValueError,"twin drift"):
            kick_response(x,v,acceleration,dt,old_dt,x,mass,types,n)
        end = (x+dt*v+.5*dt*(old_dt+dt)*acceleration)%1.
        result = kick_response(x,v,acceleration,dt,old_dt,end,mass,types,n)
        self.assertGreater(result["kick_at_fixed_drift_time"]["difference"]["change_max"],.1)
        with self.assertRaisesRegex(ValueError,"ordinary drift"):
            kick_response(x,v,acceleration,dt,0.,end,mass,types,n)
