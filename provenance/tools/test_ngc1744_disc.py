"""Synthetic mass registration tests without observed images."""
import unittest

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

from ngc1744_disc import (CENTRE, DISTANCE_MPC, EDGES, HI_MASS_PER_FLUX, prepare,
                          redistribute, stellar_origin)


class DiscTest(unittest.TestCase):
    def test_mass_and_edges(self):
        m, target, scale = redistribute(np.array([0., 8., 16., 17.]),
                                        np.array([5., -2., 3., 1.]), EDGES)
        np.testing.assert_allclose(m, [3.,0.,3.,1.])
        np.testing.assert_allclose(target[:3], [3.,4.,0.])
        np.testing.assert_allclose(scale[:3], [.6,1.,1.])
        for r, v in ((640.,1.), (16.,-1.), (3.,np.nan)):
            with self.assertRaises(ValueError):
                redistribute(np.array([r]),np.array([v]),EDGES)

    def test_sky_to_disc(self):
        # Offsets along PA and PA + 90 degrees with known deprojection.
        origin = SkyCoord(*CENTRE, frame="icrs")
        sky = origin.directional_offset_by([162.,252.]*u.deg,[10.,12.]*u.arcsec)
        rows = [dict(r_inner_arcsec=lo, r_outer_arcsec=hi,
                     pixels_in_source_mask=int(lo < 32),
                     detected_hi_mass_msun=float(lo < 32)*HI_MASS_PER_FLUX*DISTANCE_MPC**2)
                for lo,hi in zip(EDGES[:-1],EDGES[1:])]
        result = prepare(sky,np.ones(2),rows)
        np.testing.assert_allclose(result["major_arcsec"],[10.,0.],atol=1e-6)
        np.testing.assert_allclose(result["minor_arcsec"],[0.,12./np.cos(np.deg2rad(62))],atol=1e-6)
        rows[0]["detected_hi_mass_msun"] = 0.
        with self.assertRaises(AssertionError):
            prepare(sky,np.ones(2),rows)

    def test_registration(self):
        angle = np.deg2rad(162.)
        matrix = np.diag([-0.75,0.75])
        gas = np.array([7.,3.])
        star = gas+np.array([-np.sin(angle),np.cos(angle)])
        np.testing.assert_allclose(stellar_origin(star,gas,matrix),[.75,0.],atol=1e-12)
        np.testing.assert_array_equal(stellar_origin(gas,gas,matrix),[0.,0.])

    def test_angular_mass(self):
        from ngc1744_disc import angular_audit
        import json
        # A zero-net ring can have a dipole. The opposite change in the
        # second ring cancels it globally. A central mass has no phase.
        x = np.array([1.,-1.,-3.,3.,0.])
        y = np.zeros_like(x)
        signed = np.array([2.,-2.,3.,-2.,4.])
        edges = np.array([0.,.5,2.,4.,6.])
        mass = redistribute(abs(x),signed,edges)[0]
        def audit(a,b):
            data = angular_audit(dict(major_arcsec=a,minor_arcsec=b,signed_hi_msun=signed,
                                      hi_msun=mass,edges_arcsec=edges))
            json.dumps(data,allow_nan=False)
            np.testing.assert_array_equal(data["removed_negative_msun"],[0.,2.,2.,0.])
            return data["modes"]
        modes = audit(x,y)
        np.testing.assert_allclose(modes["1"]["change_xy_msun"],[[0,0],[-4,0],[4,0],[0,0]])
        self.assertAlmostEqual(modes["1"]["sum_ring_change_amplitudes_over_disc"],8/5)
        np.testing.assert_allclose(modes["2"]["change_xy_msun"],0.)
        rotated = audit(-y,x)
        np.testing.assert_allclose(rotated["3"]["change_xy_msun"],[[0,0],[0,4],[0,-4],[0,0]])
        mass[0] += 1
        with self.assertRaises(AssertionError):
            audit(x,y)
