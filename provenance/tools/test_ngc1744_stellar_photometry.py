"""Synthetic tests of centre sensitivity without real maps or velocities."""
import unittest
import numpy as np

from ngc1744_stellar_photometry import centre_support


class CentreTest(unittest.TestCase):
    def setUp(self):
        y,x = np.indices((101,101))
        self.image = .1+np.exp(-((x-50.5)**2+(y-50.5)**2)/400)
        self.mask = np.zeros_like(x)

    def run_grid(self):
        return centre_support(self.image,self.mask,{'P3':(50.5,50.5),'HI':(54.5,50.5)},
                              np.diag([-1.,1.]),.1,.01,[0,16,32])

    def test_offset(self):
        rows = self.run_grid()
        for centred,shifted in zip(rows[::2],rows[1::2]):
            self.assertAlmostEqual(centred['asymmetry_nominal'],0)
            self.assertGreater(shifted['asymmetry_nominal'],.01)
            self.assertGreater(shifted['asymmetry_higher_sky'],shifted['asymmetry_lower_sky'])

    def test_shared_mask(self):
        self.mask[56:63,51:56] = 1
        self.image[43,52] = np.nan
        rows = self.run_grid()
        self.assertLess(rows[0]['common_fraction'],1)
        for first,second in zip(rows[::2],rows[1::2]):
            self.assertEqual(first['common_pairs'],second['common_pairs'])
            self.assertAlmostEqual(first['asymmetry_nominal'],0)

    def test_nonpositive(self):
        self.image.fill(.05)
        self.assertIsNone(self.run_grid()[0]['asymmetry_nominal'])
        self.mask.fill(1)
        with self.assertRaises(ValueError):
            self.run_grid()


class SkyInterval(unittest.TestCase):
    def test_full_interval(self):
        from ngc1744_stellar_photometry import sky_order
        rows = [dict(centre=name,mean_signed_MJy_sr=mean,mean_abs_difference_MJy_sr=res)
                for name,mean,res in (("P3",2.,1.),("HI",3.,1.6))]
        self.assertEqual(sky_order(rows,.1)["lower_asymmetry_over_sky_interval"],"P3")
        self.assertEqual(sky_order(rows[::-1],.1)["lower_asymmetry_over_sky_interval"],"P3")
        result = sky_order(rows,.5)
        self.assertEqual(result["sky_order_status"],"reversal")
        self.assertAlmostEqual(result["equality_sky_shift_MJy_sr"],1/3)
        self.assertEqual(sky_order(rows,1/3)["sky_order_status"],"tie_or_unresolved")
        self.assertEqual(sky_order(rows,2.)["sky_order_status"],"nonpositive_flux")
        rows[0]["mean_abs_difference_MJy_sr"] = rows[1]["mean_abs_difference_MJy_sr"] = 0.
        self.assertEqual(sky_order(rows,.5)["sky_order_status"],"tie_or_unresolved")
        with self.assertRaises(ValueError):
            sky_order(rows,-1.)

    def test_anisotropic_sampling(self):
        from ngc1744_disc import disc_offsets
        image = np.ones((161,161))
        matrix = np.diag([2.,.25])
        rows = centre_support(image,np.zeros_like(image),{"P3":(80.,80.),"HI":(81.,80.)},
                              matrix,0.,.1,[0.,16.])
        y,x = np.mgrid[-75:76,-75:76]
        u,v = disc_offsets(2*x,.25*y)
        count = np.count_nonzero((np.hypot(u,v)<16)&((y>0)|((y==0)&(x>0))))
        for row in rows:
            self.assertEqual(row["common_pairs"],count)
            self.assertEqual(row["sky_order_status"],"tie_or_unresolved")


class Registration(unittest.TestCase):
    def test_distortion_and_translation(self):
        from astropy.io.fits import Header
        from astropy.coordinates import SkyCoord
        from ngc1744_disc import disc_offsets, stellar_origin
        from ngc1744_stellar_photometry import registration
        # The reference pixel is the gas origin. Include rotation and a parity flip.
        matrix = np.array([[-.6,.45],[.45,.6]])
        header = Header(dict(CTYPE1="RA---TAN",CTYPE2="DEC--TAN",RADESYS="ICRS",
                             CRPIX1=51.,CRPIX2=51.,CRVAL1=359.999,CRVAL2=-26.))
        for i,j in np.ndindex((2,2)):
            header[f"CD{i+1}_{j+1}"] = matrix[i,j]/3600
        hi = SkyCoord(359.999,-26.,unit="deg")
        star = np.array([47.3,52.8])
        pixels = np.array([[50,60,25],[50,40,75]])
        x,y = disc_offsets(*(matrix@(pixels-star[:,None])))
        offset = stellar_origin(star,[50.,50.],matrix)
        maps = dict(major_arcsec=x,minor_arcsec=y,origin_in_hi_disc_arcsec=offset)
        baseline = registration(header,hi,pixels,maps)
        self.assertLess(baseline["linear_minus_tan"]["max_arcsec"],1.e-5)
        self.assertNotIn("sip_minus_tan",baseline)
        header.update(A_ORDER=2,B_ORDER=2,A_2_0=.001,B_0_2=0.)
        result = registration(header,hi,pixels,maps)
        self.assertEqual(result["linear_minus_tan"],baseline["linear_minus_tan"])
        self.assertEqual(header["CTYPE1"],"RA---TAN")
        peak = result["sip_minus_tan"]
        self.assertEqual(peak["peak_pixel_xy"],[25,75])
        np.testing.assert_allclose(peak["peak_major_minor_arcsec"],disc_offsets(*(.625*matrix[:,0])),atol=1.e-6)
        maps["origin_in_hi_disc_arcsec"] = (0.,0.)
        lost = registration(header,hi,pixels,maps)["linear_minus_tan"]
        self.assertAlmostEqual(lost["max_arcsec"],np.linalg.norm(offset),places=5)


class MosaicHistory(unittest.TestCase):
    def test_paired_headers(self):
        from astropy.io.fits import Header
        from ngc1744_mosaic import verify
        image = Header(dict(CTYPE1="RA---TAN",CTYPE2="DEC--TAN",RADESYS="ICRS",
                            A_ORDER=3,B_ORDER=3,AP_ORDER=3,BP_ORDER=3))
        for j in (1,2):
            for key,value in dict(VER="WDRIZZLE 3",GEOM="Header WCS",DATA=f"input{j}",
                                  COEF="/example/ch1_new2_coeffs.txt",OUDA="NGC1744.1_dr.fits",
                                  INXC=129.,INYC=129.,PIXF=.75).items():
                image[f"D{j:03d}{key}"] = value
        mask = image.copy()
        self.assertEqual(verify(image,mask)["shared_history"]["input_count"],2)
        mask["D002DATA"] = "another"
        with self.assertRaisesRegex(ValueError,"Different"):
            verify(image,mask)
        mask["D002COEF"] = "none"
        with self.assertRaisesRegex(ValueError,"geometry"):
            verify(image,mask)
        del mask["D002COEF"]
        with self.assertRaisesRegex(ValueError,"Incomplete"):
            verify(image,mask)
        image["CTYPE1"] = "RA---TAN-SIP"
        with self.assertRaisesRegex(ValueError,"projection"):
            verify(image,image)
