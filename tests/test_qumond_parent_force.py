import unittest
import numpy as np

from qumond_parent_force import measure,regions,sample,uniform


class Force(unittest.TestCase):
    def test_plane_wave(self):
        # A 1-D periodic cosine has antisymmetric face forces and zero mean boost flux.
        n = 16
        angle = 2*np.pi*(np.arange(n)+.5)/n
        p,amp,a0 = .7,.1,.03
        field = np.broadcast_to(1+amp*np.cos(angle),(n,n,n))
        newton,mond = uniform(field,p,a0)
        face = -p*amp*np.sin(2*np.pi*np.arange(1,n+1)/n)/(2*n*np.sin(np.pi/n))
        face[[n//2-1,n-1]]=0.
        boosted = face/2+np.sign(face)*np.sqrt(face**2/4+a0*abs(face))
        for cube,ref in ((newton,face),(mond,boosted)):
            np.testing.assert_allclose(cube[0,0,:,0],.5*(ref+np.roll(ref,1)),atol=2.e-10)
            np.testing.assert_allclose(cube[...,1:],0.,atol=1.e-15)
        flat = uniform(np.ones_like(field),p,a0)
        np.testing.assert_array_equal(flat,np.zeros_like(flat))

    def test_periodic_covariance(self):
        rng = np.random.default_rng(8)
        rho = 1+.02*rng.normal(size=(12,)*3)
        for a,b in zip(uniform(rho,1.,.1),uniform(np.roll(rho.T,2,0),1.,.1)):
            np.testing.assert_allclose(np.roll(a.transpose(2,1,0,3)[...,::-1],2,0),b,atol=1.e-14)
        a,b = uniform(rho,1.,0.)
        np.testing.assert_array_equal(a,b)

    def test_interface(self):
        parts = []
        for lev in (4,5):
            n = 2**lev
            xyz = (np.indices((n,)*3).reshape(3,-1).T+.5)/n
            xyz = xyz[(np.max(abs(xyz-.5),axis=1)<.125)==(lev==5)]
            parts.append(np.column_stack((np.zeros(len(xyz)),np.full(len(xyz),lev),xyz,np.full(len(xyz),1/n))))
        rows = np.vstack(parts)
        masks = regions(rows)
        self.assertEqual(masks["coarse_face"].sum(),6*4**2)
        self.assertEqual(masks["fine_face"].sum(),8**3-6**3)
        np.testing.assert_array_equal(sum(v.astype(int) for k,v in masks.items() if k!="all"),1)
        z,y,x = (np.indices((64,)*3)+.5)/64
        val = sample(np.stack((x,y,z),axis=-1),rows)
        np.testing.assert_array_equal(val,rows[:,2:5])
        stats = measure(-val,val,rows[:,5]**3)
        self.assertAlmostEqual(stats["relative_rms"],2.)
        self.assertAlmostEqual(stats["cosine"],-1.)
