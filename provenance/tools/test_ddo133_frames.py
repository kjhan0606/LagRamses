import unittest
import numpy as np
from ddo133_frames import components, counts


class LocalFrames(unittest.TestCase):
    def test_field_offset(self):
        x,y = np.mgrid[-3.5:4.,-3.5:4.]
        plane = np.array([-x+2.,-y-1.])
        xy = np.array([[1.,-1.,0.],[0.,0.,1.]])
        raw,relative,even = components(plane,xy,1.)
        np.testing.assert_allclose(raw,[-1.,3.,2.])
        np.testing.assert_allclose(relative,1.)
        np.testing.assert_allclose(even,1.)

    def test_consistency(self):
        a = np.zeros((48,3,4,3,19))
        a[...,0] = 1.
        a[0,:,:,:,1] = 2.
        a[1,1,:,0,1] = 2.
        a[2,1,:,2,0] = np.nan
        rows,tests = counts(a)
        r, = [t for t in tests if t["beam"]=="point" and t["ml"]=="all" and t["centre"]=="both"
              and t["model"]=="nfw" and t["frame"]=="all"]
        self.assertEqual((r["valid"],r["always_negative"],r["uncertain"]),(423,1,1))


if __name__=="__main__":
    unittest.main()
