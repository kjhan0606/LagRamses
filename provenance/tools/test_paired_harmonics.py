import unittest
import numpy as np
from scipy.fft import irfftn

from paired_harmonics import (N,average,compare,force_prediction,lift,modes,reconstruct,shells)


class Harmonics(unittest.TestCase):
    def test_mass_and_orientation(self):
        n=32
        def leaves(m):
            idx=np.arange(m**3)
            x,y,z = (idx//a%m for a in (1,m,m*m))
            inner=(np.maximum.reduce([abs(i+.5-m/2) for i in (x,y,z)])<m/8)
            use=inner if m==2*n else ~inner
            val=1+((x+.5)+2*(z+.5))/m
            return np.array([idx*0,idx*0+int(np.log2(m)),idx,val,val]).T[use]
        c=np.vstack([leaves(n),leaves(2*n)])
        out=reconstruct(c,n)
        self.assertEqual(out[15,16,14],1+(14.5+31)/n)
        c[-1]=c[-2]
        with self.assertRaises(AssertionError):
            reconstruct(c,n)

    def test_top_hat(self):
        n=64
        xyz=np.indices((n,)*3)+.5
        phase=np.einsum("ijkl,i->jkl",xyz,[1,3,-2])*2*np.pi/n
        rho=1+.02*np.cos(phase)*np.prod(np.sinc(np.array([1,3,-2])/n))
        up=irfftn(lift(rho,64,7),norm="forward")
        np.testing.assert_allclose(up,.02*np.cos(phase),atol=1.e-15,rtol=0)
        self.assertEqual((shells(N)<=49).sum()-1,1418)
        self.assertLess(np.linalg.norm(modes(average(rho,32))[shells(32)>49]),1.e-14)

    def test_gravity_sign_and_zero_scale(self):
        x=(np.arange(32)+.5)/32
        rho=np.broadcast_to(1+.01*np.cos(2*np.pi*x),(32,)*3)
        self.assertEqual(np.max(abs(force_prediction(rho,64,.02,1.e14,a0=0.))),0.)
        f=force_prediction(rho,64,.02,1.e14)
        self.assertGreater(compare(f[:,:,1],modes(rho)[:,:,1])["cosine"],.99999)
        self.assertGreater(abs(f[0,0,3]),abs(f[0,0,1])*.01)
        self.assertLess(np.max(abs(f[:,1:,:])),abs(f[0,0,1])*1.e-12)

    def test_time_scaling(self):
        z,y,x=np.indices((32,)*3)
        rho=1+.02*np.sin(2*np.pi*(2*x-y+2*z)/32)
        a=force_prediction(rho,64,.02,1.e14)
        b=force_prediction(rho,64,.02,2.e14)
        np.testing.assert_array_equal(4*a,b)
        self.assertGreater(np.vdot(a,modes(rho)).real,0)


if __name__=="__main__":
    unittest.main()
