import json
import unittest

import numpy as np

from test_zoom_halo_transfer import fixture
from rar_zoom_source import forces
from rar_zoom_octants import compare


class ZoomOctants(unittest.TestCase):
    def test_cdm_angles_and_frames(self):
        _,d = fixture()
        phi = np.arange(16)*np.pi/8
        d["azimuths_rad"] = phi.tolist()
        g = np.ones((6,16))*1.e-11
        for key,a in (("baryon",g),("qumond",2*g),("halo",2*g)):
            d["fields"][key] = dict(inward_m_s2=a.tolist(),median_m_s2=np.median(a,axis=1).tolist())
        d["centre_acceleration_m_s2"] = {k:[0.,0.,0.] for k in d["fields"]}
        def measure():
            return compare(d,55.,[0,1,2])["frames"]
        self.assertEqual(measure()["relative"]["angular_shift_kms"],0.)
        total = 2*g
        total[1] += .4e-11*np.cos(3*phi)
        d["fields"]["halo"]["inward_m_s2"] = total.tolist()
        frames = measure()
        self.assertGreater(abs(frames["relative"]["angular_shift_kms"]),.1)
        np.testing.assert_allclose(frames["relative"]["q_minus_mean_kms"],0.,atol=1.e-12)
        d["centre_acceleration_m_s2"]["halo"] = [3.e-11,0.,0.]
        self.assertIsNone(measure()["box"]["q_minus_full_kms"])
        self.assertEqual(measure()["relative"],frames["relative"])
        with self.assertRaises(ValueError):
            compare(d,55.,[0,1,1])

    def test_translation_in_real_solver(self):
        n = 32
        x,y,z = np.indices((n,)*3)-16
        dark = 1.e6*np.exp(-((x-1.)**2+y*y+z*z)/25.)
        stars = 1.e7*np.exp(-(x*x+y*y+5*z*z)/40.)
        meta = dict(mesh=n,cell_kpc=.5,center_grid=[16.]*3,scale_factor=1.,
                    wave=None,dark_component="cdm",mass_msun=dict(cdm=dark.sum()),snapshot="synthetic")
        d = forces(stars,dark,meta,[1.,2.,3.],[0,0,1],[1,0,0])
        self.assertGreater(d["centre_acceleration_m_s2"]["halo"][0],0)
        frames = compare(d,55.,[0,1,2])["frames"]
        json.dumps(frames,allow_nan=False)
        for row in frames.values():
            self.assertAlmostEqual(row["q_minus_full_kms"]+row["angular_shift_kms"],row["q_minus_mean_kms"])
        self.assertNotEqual(frames["box"]["full"],frames["relative"]["full"])
