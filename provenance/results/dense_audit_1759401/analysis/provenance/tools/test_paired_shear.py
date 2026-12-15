import unittest
import numpy as np
from paired_shear_audit import check_force, exact, masks
from paired_shear_ic import velocity
from paired_sonic import leaf_keys


class ShearTest(unittest.TestCase):
    def test_uniform_flow(self):
        x = np.arange(16)/16
        np.testing.assert_array_equal(exact(x,"uniform",1.,125000.),velocity(x,"uniform").T)

    def test_rotation(self):
        x = np.array([0.,.125])
        np.testing.assert_allclose(exact(x,"advected",.125,40.),
                                   [[40.,0.,-20.],[40.,20.,0.]],atol=1.e-12)
        np.testing.assert_allclose(exact(x,"stationary",.7,40.),
                                   [[0.,20.,0.],[0.,0.,20.]],atol=1.e-12)

    def test_masks(self):
        for b in (4,5):
            a,c = leaf_keys(b,b),leaf_keys(b+1,b)
            levels = np.repeat([b,b+1],[len(a),len(c)])
            cuts = masks(levels,np.r_[a,c],b)
            np.testing.assert_array_equal(np.sum(list(cuts.values()),axis=0),np.ones(len(levels)))
            self.assertEqual(cuts["coarse_face"].sum(),6*4**(b-2))

    def test_zero_forces(self):
        log = "IC/namelist omega_b consistent:\n"*2
        for lev,count,flags in ((4,4096,64),(5,512,0)):
            log+=f"RAR_SHEAR_ZERO 0 {lev} {count}\n"
            log+=f"[RAR_AMR_MAP] source=ic_refmap_preserved level={lev} step=0 active={count} flagged={flags}\n"
        check_force(log,4,0)
        for bad in (log.replace("512","511"),log+log,log.replace("flagged=64","flagged=0")):
            with self.assertRaises(ValueError):
                check_force(bad,4,0)
