"""Projected discs with known circular and sine coefficients."""
import unittest
from unittest.mock import patch

import numpy as np
from astropy.wcs import WCS

import ngc2403_outer_velocity as outer


class OuterVelocityTest(unittest.TestCase):
    def test_asymmetric_detection_and_shared_masks(self):
        wcs = WCS(naxis=2)
        wcs.wcs.ctype = ["RA---SIN","DEC--SIN"]
        wcs.wcs.crval = [outer.RA,outer.DEC]
        wcs.wcs.cdelt = [-8/3600,8/3600]
        wcs.wcs.crpix = [151,151]
        east,north = outer.offsets(wcs,(301,301))
        # Position angles east of north. Place a unit vector along the receding axis.
        inc,pa = np.deg2rad([62.9,123.7])
        along = np.array([np.sin(pa),np.cos(pa)])
        across = np.array([np.cos(pa),-np.sin(pa)])
        sky = np.array([east,north])
        major = along @ sky.reshape(2,-1)
        minor = across @ sky.reshape(2,-1)/np.cos(inc)
        theta = np.arctan2(minor,major).reshape(east.shape)
        radius = np.hypot(major,minor).reshape(east.shape)
        speeds = np.array([122.,142.,135.])
        circular = np.select([radius<14,radius<16],speeds[:2],default=speeds[2])
        v = outer.VSYS+np.sin(inc)*(circular*np.cos(theta)+12*np.sin(theta))
        flux = np.where(np.cos(theta-.3)>.3,5.,1.)
        # Different missing regions for the two observations. A zero moment-1
        # is a valid velocity if independently supported by the intensity map.
        na = np.where((theta>1.5)&(theta<2.0),np.nan,v)
        ro = np.where((theta<-.2)&(theta>-.8),np.nan,v)
        maps = {"NA_MOM0":flux, "RO_MOM0":flux, "NA_MOM1":na,"RO_MOM1":ro}
        geometry = {"radius_kpc":outer.RADII.tolist(), "inclination":[{"central_deg":62.9}]*3,
                    "position_angle":[{"central_deg":123.7}]*3}
        with patch.object(outer,"load_maps",return_value=(maps,wcs)):
            cases,rows = outer.analyze(None,geometry)
        rings = cases["constant"]
        for speed,ring in zip(speeds,rings):
            red = ring["reductions"]
            self.assertLess(red["NA_common"]["detected_fraction_inside_image"],
                            red["NA_native"]["detected_fraction_inside_image"])
            self.assertEqual(red["NA_common"]["fits"],red["RO_common"]["fits"])
            for fit in red["NA_native"]["fits"].values():
                np.testing.assert_allclose(fit["joint_cos_sin_km_s"],[speed,12.],atol=1e-9)
            for key in ("pixels","moment0","rotation_leverage"):
                self.assertTrue(0<red["NA_native"]["azimuth_support"][key]["bright_fraction"]<1)
            sector_leverage = red["NA_native"]["azimuth_support"]["rotation_leverage"]["per_sector"]
            self.assertAlmostEqual(sum(sector_leverage), red["NA_native"]["fits"]["all"]["leverage"])
        row, = [r for r in rows if (r["geometry"],r["reduction"],r["selection"],r["model"])
                == ("constant","NA_native","all","cos_sin")]
        t = np.log(15/13)/np.log(17/13)
        c = 2*np.log10(speeds)
        self.assertAlmostEqual(row["contrast_dex"],c[1]-(1-t)*c[0]-t*c[2])
        self.assertAlmostEqual(east[150,150],0.,places=10)
        self.assertGreater(east[150,149],0.)
        self.assertGreater(north[151,150],0.)

    def test_one_axis_and_systemic_shift(self):
        theta = np.zeros(3)
        v = np.full(3,220.)
        fit = outer.ring_fit(theta,v,np.ones(3),60.)
        self.assertIsNone(fit["joint_cos_sin_km_s"])
        shifted = outer.ring_fit(theta,v-1.6,np.ones(3),60.)
        self.assertAlmostEqual(shifted["circular_speed_km_s"]-fit["circular_speed_km_s"],1.6*fit["dvc_dvsys"])
        self.assertIsNone(outer.ring_fit(theta+np.pi/2,v,np.ones(3),60.))


if __name__ == "__main__":
    unittest.main()
