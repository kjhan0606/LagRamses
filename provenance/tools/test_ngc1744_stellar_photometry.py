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
