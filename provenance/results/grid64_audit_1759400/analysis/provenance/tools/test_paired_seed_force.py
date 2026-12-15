import unittest
import numpy as np
from paired_seed_force import ceiling, measure, recover, rms, synthesize
from qumond_parent_force import spectral_gap


class Periodic(unittest.TestCase):
    def test_constant_magnitude(self):
        # Alternating blocks with sign reversal under a half-period shift.
        n=32
        j=np.array([[1],[0],[0]])
        g=np.zeros((n,n,n,3))
        g[...,0]=np.where(np.arange(n)<n//2,2.,-2.)
        result,_=measure(g,g,j,np.array([2.]),a0=4.)
        self.assertAlmostEqual(result["qumond_rms"],ceiling(2.,4.))
        self.assertAlmostEqual(result["alignment"],1.)
        self.assertAlmostEqual(result["gap_over_lcdm"],1.)
        self.assertEqual(ceiling(0.,3.),0.)
        for a,b in ((-1.,1.),(1.,-1.),(np.nan,1.)):
            with self.assertRaises(ValueError):
                ceiling(a,b)

    def test_oblique(self):
        j=np.array([[1,3],[-2,1],[3,-2]])
        c=j*np.array([.8+.2j,-.4+.7j])
        for n in (32,64):
            g=synthesize(j,c,n)
            np.testing.assert_allclose(recover(j,g),c,rtol=1.e-13,atol=1.e-15)
            row,_=measure(g,g,j,np.array([2,2]),a0=0.)
            self.assertAlmostEqual(row["outside_input_power_fraction"],0.)
            self.assertEqual(row["gap_over_lcdm"],0.)
            row,_=measure(g,g,j,np.array([2,2]),a0=2.)
            self.assertLess(row["qumond_rms"],row["algebraic_rms"])
            self.assertLess(row["algebraic_rms"],row["upper_bound"])
            self.assertGreater(row["outside_input_power_fraction"],0.)
        with self.assertRaises(ValueError):
            synthesize(j,c,6)

    def test_one_dimensional(self):
        g=synthesize(np.array([[0],[0],[1]]),np.array([[0],[0],[.2j]]),32)
        amp=np.linalg.norm(g,axis=-1)
        expected=g*(.5+np.sqrt(.25+1./amp))[...,None]
        np.testing.assert_allclose(spectral_gap(g,1.)+g,expected,rtol=2.e-12,atol=1.e-15)
        self.assertLess(rms(expected),ceiling(rms(g),1.))


if __name__=="__main__":
    unittest.main()
