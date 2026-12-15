import unittest

import numpy as np

from ngc1744_light_maps import light_maps


class LightMapTest(unittest.TestCase):
    def setUp(self):
        self.matrix = np.diag([-1.,1.])
        y, x = np.indices((101,101))
        pa = np.deg2rad(162.)
        a = (50-x)*np.sin(pa)+(y-50)*np.cos(pa)
        b = ((50-x)*np.cos(pa)-(y-50)*np.sin(pa))/np.cos(np.deg2rad(62.))
        self.r = np.hypot(a,b)
        angle = np.arctan2(b,a)
        self.image = 1.-self.r*.01+.12*np.cos(angle)+.25*np.sin(2*angle)
        self.mask = (angle > .2) & (angle < .9)
        self.edges = np.arange(0,41,4)

    def run_maps(self, sky=.1):
        return light_maps(self.image,self.mask,(50,50),self.matrix,sky,self.edges)

    def test_pixel_registration(self):
        maps, _, pixels = light_maps(self.image,self.mask,(50,50),self.matrix,0.,self.edges,return_pixels=True)
        x,y = pixels
        np.testing.assert_allclose(self.r[y,x],np.hypot(maps["major_arcsec"],maps["minor_arcsec"]))
        np.testing.assert_array_equal(maps["observed"],~self.mask[y,x])
        self.assertNotIn("pixels",maps)

    def test_bar_with_missing_wedge(self):
        maps, rows = self.run_maps()
        inside = self.r < 40
        expected = (self.image[inside]-.1)*1e9*np.deg2rad(1/3600)**2
        np.testing.assert_allclose(maps['harmonic'],expected,atol=1e-14)
        self.assertTrue(np.any(abs(maps['mean']-expected)>1e-5))
        np.testing.assert_array_equal(maps['mean'][maps['observed']],maps['harmonic'][maps['observed']])
        for row in rows:
            use = (self.r[inside]>=row['inner_arcsec']) & (self.r[inside]<row['outer_arcsec'])
            for name in ('mean','harmonic'):
                self.assertAlmostEqual(maps[name+'_circular'][use].sum(),maps[name][use].sum())

    def test_signed_sky_response(self):
        self.image[50,54] = np.nan
        _, rows = self.run_maps()
        maps, high = self.run_maps(1.1)
        self.assertTrue(np.isfinite(maps['harmonic']).all())
        self.assertGreater(high[-1]['harmonic_negative_mJy'],0.)
        for normal, raised in zip(rows,high):
            self.assertAlmostEqual(normal['harmonic_mJy']-raised['harmonic_mJy'],
                                   normal['sky_response_mJy_per_MJy_sr'])

    def test_shift_matches_refitting_masked_pixels(self):
        from ngc1744_source import sky_shift
        geometry = dict(pixel_to_east_north_arcsec=self.matrix,large_scale_sky_rms_MJy_sr=.03)
        base, _ = self.run_maps()
        for sigma in (-1,1):
            delta, pixel = sky_shift(geometry,sigma)
            refit, _ = self.run_maps(.1+delta)
            for key in ("harmonic","mean","harmonic_circular","mean_circular"):
                np.testing.assert_allclose(base[key]-pixel,refit[key],rtol=0,atol=1e-14)

    def test_no_support(self):
        self.mask[self.r < 4] = True
        with self.assertRaises(ValueError):
            self.run_maps()
