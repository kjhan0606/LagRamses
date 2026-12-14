from itertools import product
from pathlib import Path
import json
import tempfile
import unittest

import numpy as np

from ngc2403_bend_data import observation, residual, audit, W, R, M_PER_KPC
from ngc2403_external_halo import dm_v2


class SixRing(unittest.TestCase):
    def test_corners_and_inverse(self):
        v = np.array([61.,68.,74.,77.,80.,85.])
        e = np.array([1.,2.,1.,.5,2.,1.])
        obs = observation(v,e)
        corners = np.array(list(product((-1.,1.),repeat=6)))
        bends = np.log10((v+corners*e)**2/R)@W
        np.testing.assert_allclose(obs['box_dex'],[min(bends),max(bends)],atol=1.e-14)
        pred = np.array([min(bends),obs['observed_dex'],max(bends)])
        np.testing.assert_allclose(residual(obs,pred)['minimum_quoted_error_multiplier'],[1,0,1],atol=1.e-12)
        scaled = observation(3*v,3*e)
        np.testing.assert_allclose(scaled['box_dex'],obs['box_dex'],atol=1.e-14)
        with self.assertRaises(ValueError):
            observation(v,v)

    def test_fractional_bound(self):
        obs = observation(np.sqrt(R)*50,np.sqrt(R))
        self.assertAlmostEqual(obs['observed_dex'],0.)
        for sign in (-1,1):
            target = sign*4*np.log10(1.01/.99)
            out = residual(obs,target)
            self.assertAlmostEqual(out['minimum_quoted_error_multiplier'],.5)
            self.assertAlmostEqual(out['minimum_fractional_speed_bound'],.01)

    def test_model_registration(self):
        r = np.r_[np.linspace(1.06,1.47,5),np.linspace(1.47,1.87,5)[1:],
                  np.linspace(1.97,2.37,5),np.linspace(2.37,2.78,5)[1:],np.arange(3.,49.)]
        cols = 'stellar_ml radius_kpc vobs sigma_vobs vbar vqumond vnfw gbar_m_s2'.split()
        rows = np.zeros(256,dtype=[(k,float) for k in cols])
        rows['stellar_ml'] = np.repeat([.29,.41,.5,.7],64)
        rows['radius_kpc'] = np.tile(r,4)
        rows['vobs'],rows['sigma_vobs'] = 90.,1.
        rows['vbar'],rows['vqumond'] = 60.,80.
        rows['vnfw'] = np.tile(np.sqrt(60**2+dm_v2(r,1.e11,100.,8.)),4)
        rows['gbar_m_s2'] = 60**2*1.e6/(rows['radius_kpc']*M_PER_KPC)
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/'ngc2403_external_halo_1324385'
            p.mkdir()
            (p/'halo.csv').write_text('distance_mpc,stellar_offset_dex,c_offset_dex,dmo_m200c_msun,r200c_kpc,concentration\n'+
                ''.join(f'3.16,{a},{b},1e11,100,8\n' for a,b in product((-.15,0,.15),(-.11,0,.11))))
            out = audit(rows,Path(d))
            json.dumps(out,allow_nan=False)
            self.assertEqual(len(out['cases']),4)
            rows['vobs'][64] += 1
            with self.assertRaises(AssertionError):
                audit(rows,Path(d))
