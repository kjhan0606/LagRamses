"""Check the units, inward sign, and source selection of the baryon ring field."""
import unittest

import numpy as np

from rar_zoom_source import point_forces
from rar_zoom_ring_forces import midplane_rar
from ramses_snapshot_units import M_PER_KPC


class BaryonRingTests(unittest.TestCase):
    def test_same_galaxy_rar(self):
        gbar = 1.2e-10
        empirical = gbar/(1-np.exp(-1.))
        ring = dict(newtonian_gas_stars_inward_median_m_s2=gbar,
                    newtonian_baryon_inward_median_m_s2=100*gbar,
                    inward_force_median_m_s2=2*empirical, azimuths_in_center_leaf=0,
                    gas_rotation_acceleration_m_s2=empirical/2)
        report = midplane_rar(ring)
        self.assertEqual(report["flags"], [])
        self.assertAlmostEqual(report["gravity_residual_dex"], np.log10(2.))
        self.assertAlmostEqual(report["gas_rotation_residual_dex"], -np.log10(2.))
        ring["azimuths_in_center_leaf"] = 1
        self.assertIsNone(midplane_rar(ring)["gravity_residual_dex"])
        ring.update(azimuths_in_center_leaf=0, newtonian_gas_stars_inward_median_m_s2=-gbar)
        self.assertIsNone(midplane_rar(ring)["gas_rotation_residual_dex"])

    def test_periodic_cosine(self):
        n, dx, amplitude, mass = 32, 1.5, .25, 1.e7
        theta = 2*np.pi/n
        x = np.arange(n)[:,None,None]
        baryons = np.broadcast_to(mass*(1+amplitude*np.cos(theta*x)), (n,n,n))
        # A quarter-period sample lies on the x axis. The central force vanishes.
        points = np.array([[n//4,n//2,n//2]])
        meta = dict(cell_kpc=dx,center_grid=[0,n//2,n//2])
        radial = np.array([[1.,0,0]])
        # Physical Fourier-mode force with the Poisson and gradient grid symbols.
        density = amplitude*mass/(dx*M_PER_KPC)**3 * 1.98847e30
        k2 = (2*np.sin(theta/2)/(dx*M_PER_KPC))**2
        k_grad = (8*np.sin(theta)-np.sin(2*theta))/(6*dx*M_PER_KPC)
        expected = 4*np.pi*6.67430e-11*density*k_grad/k2
        dark = 2*baryons
        for source in (dark, np.zeros_like(dark)):
            got = point_forces(baryons,source,meta,points,radial,baryons_only=True)
            self.assertEqual(set(got), {"baryon"})
            np.testing.assert_allclose(got["baryon"], expected,rtol=1.e-4,atol=0)
        fields=point_forces(baryons,dark,meta,points,radial)
        no_halo = point_forces(baryons, None, meta, points, radial)
        self.assertEqual(set(no_halo), {"baryon", "qumond"})
        np.testing.assert_array_equal(no_halo["qumond"], fields["qumond"])
        np.testing.assert_allclose(fields["halo"],3*fields["baryon"],rtol=1.e-12,atol=0)
