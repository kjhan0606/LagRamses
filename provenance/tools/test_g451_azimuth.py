import unittest
import numpy as np
from g451_azimuth import check_leaves, contrast, diameters, inward, validate


class DirectionTest(unittest.TestCase):
    def test_symmetric_field_with_arbitrary_reference_cell(self):
        e = np.array([[1.,0.,0.],[0.,1.,0.],[-1.,0.,0.],[0.,-1.,0.]])
        samples = np.vstack(([6.,8.,3.],-2*e))
        los = inward(samples,1.,e,np.arange(5))[0]
        np.testing.assert_allclose(los,[8.,10.,-4.,-6.])
        np.testing.assert_allclose(diameters(los),[2.,2.])

    def test_difference_precedes_reduction(self):
        x = np.array([1., 2., 3., -5.])
        y = np.array([0., 9., 2.5, -6.])
        d = contrast(x,y,8.)
        self.assertEqual(d["rays"]["positive"],3)
        self.assertEqual(d["rays"]["median"],.75)
        self.assertEqual(d["difference_of_medians"],.25)
        self.assertEqual(d["diameters"]["negative"],1)
        self.assertEqual(d["proper_rays"]["positive"],4)
        self.assertEqual(d["proper_diameters"]["positive"],2)
        self.assertRaises(ValueError,contrast,x,y[:-1],1.)

    def test_nonpositive_and_missing_angles(self):
        validate(np.array([-1.,0.,0.,2.]),dict(peculiar_m_s2=0.,nonpositive_peculiar_samples=3))
        for x in ([],[1],[1,2,3],[1,np.nan]):
            self.assertRaises(ValueError,diameters,x)

    def test_grid_and_child_bits(self):
        p = np.array([[3.,4.,7.],[2.,5.,6.]])/256
        grid = (128+2)*128+3
        keys = np.array([[8,8*grid+5],[8,8*grid+2]])
        check_leaves(p,keys)
        self.assertRaises(ValueError,check_leaves,p,keys[::-1])
        self.assertRaises(ValueError,check_leaves,p+1.,keys)

    def test_rank_sign_tie(self):
        d = contrast(np.array([1.,2.,3.,4.]),np.array([1.,4.,3.,2.]),0.)
        self.assertEqual(d['rays']['zero'],2)
        self.assertEqual(d['diameters']['zero'],2)


if __name__=="__main__":
    unittest.main()
