"""Synthetic tests only. No snapshot or MPI dependency."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import h5py
import numpy as np

import g451_spin_transport as spin


class Transport(unittest.TestCase):
    def test_support(self):
        mask = np.ones((12,)*3,bool)
        for point in [(0,0,0),(7,7,7),(11,2,4)]:
            mask[point] = False
        valid = spin.support(mask)
        for p in np.ndindex(valid.shape):
            slices = tuple(slice(2*(i//2),2*(i//2)+6) for i in p)
            self.assertEqual(valid[p],mask[slices].all())

    def test_leaf_layout_and_periodicity(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(spin,"N",8), patch.object(spin,"LEVEL",4):
            path = Path(tmp)/"fixture.h5"
            a = .020007157295233967
            peak = dict(inner=True,xyz_box=[.5/16,1.5/16,15.5/16],level=4,width_kpc=a*1000/16)
            recorded = dict(step=7,peaks=dict(intersection=peak))
            with h5py.File(path,"w") as f:
                f.create_group("header").attrs.update(dict(nstep_coarse=7,omega_m=.315,h0=100.,
                                                          aexp=a,boxlen_ini=1.))
                mesh = f.create_group("amr/level_4")
                parents = np.indices((8,)*3).reshape(3,-1).T
                for i in range(3):
                    mesh[f"xg_{i+1}"] = (parents[:,i]+.5)/8
                mesh["son_flag"] = np.zeros(4096,int)
                gas = f.create_group("hydro/level_4")
                cells = (2*parents[:,None,:]+spin.CHILD_BITS).reshape(-1,3)
                for i in range(5):
                    gas[f"uold_{i+1}"] = cells@[1,16,256]+10000*i+1
            u,valid,pos,_ = spin.extract(path,"l",recorded)
            self.assertTrue(valid.all())
            np.testing.assert_allclose(pos[4,5,5],0,atol=1.e-12)
            self.assertEqual(u[0,6,7,7],1+16+15*256)
            self.assertEqual(u[2,5,6,8],20000+15+1)
            with self.assertRaises(AssertionError):
                spin.extract(path,"q",recorded)
            with h5py.File(path,"r+") as f:
                f["amr/level_4/son_flag"][0]=1
            self.assertFalse(spin.extract(path,"l",recorded)[1].all())

    def test_spin_and_contrast(self):
        x = np.array([[1.,0,0],[0,1,0],[-1,0,0],[0,-1,0]])
        v = np.cross([0,0,1],x)
        state = np.vstack([np.ones(4),v.T,np.full(4,20.)])
        j,_ = spin.spin(x,state)
        np.testing.assert_allclose(j,[0,0,1])
        other = state.copy()
        other[1:4] += np.array([3,-1,2])[:,None]
        np.testing.assert_allclose(spin.spin(x+7,other)[0],j)
        du = np.zeros((4,5,4))
        du[0,1:4] = .25*v.T
        du[1,1:4] = .125*v.T
        live = spin.aperture(x,state,du,2.)
        self.assertEqual(live["limiter"]["along_initial_spin_kpc_kms"],-.25)
        self.assertEqual(live["solver"]["norm_kpc_kms"],.5)
        self.assertEqual(live["combined"]["norm_kpc_kms"],.25)
        zero = spin.aperture(x,state,du*0,2.)
        def row(step):
            return [dict(radius_proper_kpc=1.,status="measured",steps=[dict(step,dt_code=.01)])]
        key = "llf9_minus_hllc1_contrast_kpc_kms"
        self.assertEqual(spin.paired(row(zero),row(live))[0][key],.25)
        self.assertEqual(spin.paired(row(live),row(zero))[0][key],-.25)
        du[1,4,1] = -20.
        invalid = spin.aperture(x,state,du,2.)
        self.assertIsNone(invalid["combined"])
        self.assertIsNone(spin.paired(row(zero),row(invalid))[0][key])
        self.assertEqual(spin.paired(row(live),[dict(radius_proper_kpc=1.,status="incomplete")]),[])


if __name__=="__main__":
    unittest.main()
