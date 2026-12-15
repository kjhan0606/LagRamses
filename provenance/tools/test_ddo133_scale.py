import unittest
import numpy as np
from scipy.optimize import lsq_linear
from ddo133_scale import minimum, first_loss, INCLINATION_DEG, S0, D90


class Scale(unittest.TestCase):
    def test_bounds(self):
        rng = np.random.default_rng(101)
        q = rng.uniform(5.,10.,(100,6))
        h = q+rng.normal(size=q.shape)+1.
        d,x,y = minimum(q,h,3.)
        bounds = np.sin(np.deg2rad(INCLINATION_DEG+np.array([-3.,3.])))/S0
        for i,z in enumerate(d):
            fit = lsq_linear(np.stack([q[i],-h[i]],axis=1),np.zeros(6),bounds=tuple(bounds),method="bvls")
            self.assertAlmostEqual(z,np.linalg.norm(fit.fun),places=8)
        loss = first_loss(q,h)
        take = (loss>0)&np.isfinite(loss)
        self.assertTrue(take.any())
        np.testing.assert_allclose(minimum(q[take],h[take],loss[take])[0],D90,atol=1.e-8)
        self.assertTrue((first_loss(q,q)==0).all())


if __name__=="__main__":
    unittest.main()
