"""Native perturbations evolved in matter variables on the shared dust solution."""
import ctypes
import os
import unittest

import numpy as np

from test_shared_tracks import bind as bind_scalar


def bind(path):
    mode, _ = bind_scalar(path)
    matter = ctypes.CDLL(str(path)).bimond_shared_matter
    matter.argtypes = mode.argtypes
    matter.restype = ctypes.c_int
    return mode, matter


def initial_state(metric, projected, k, box):
    """Do not infer W or a sub-ulp displacement by differencing rounded sectors."""
    return np.array([*projected[:, :2].mean(axis=0), -metric[2]/(k*box), metric[3]/box])


@unittest.skipUnless(os.getenv("BIMOND_SHARED_LIB"), "Build the shared scalar library")
class Matter(unittest.TestCase):
    def setUp(self):
        self.metric, self.matter = bind(os.environ["BIMOND_SHARED_LIB"])
        self.wave = np.array([1, -2, 2], np.int32)
        self.k = 3.
        self.box = 2*np.pi
        self.start = np.array([.04, -.03, -.07, .015])

    def advance(self, method, state, amp, lo=.5, hi=.8, steps=256, vacuum=0.):
        return method(lo, hi, 3., vacuum, self.box, 8, self.wave, steps, state, amp)

    def test_time_dependent_constraint(self):
        for vacuum in (0., 3.6):
            for seed in (*np.eye(4), self.start):
                first = np.empty((2,3))
                self.assertEqual(self.advance(self.metric, seed.copy(), first, hi=.5, vacuum=vacuum), 0)
                q = initial_state(seed, first, self.k, self.box)
                expected = first.copy()
                evolved = seed.copy()
                self.assertEqual(self.advance(self.metric, evolved, expected, steps=8192, vacuum=vacuum), 0)
                reference = initial_state(evolved, expected, self.k, self.box)
                initial = q.copy()
                errors = []
                for steps in (512, 1024, 2048, 4096):
                    q = initial.copy()
                    actual = np.empty_like(first)
                    self.assertEqual(self.advance(self.matter, q, actual, steps=steps, vacuum=vacuum), 0)
                    errors.append(float(np.max(abs(actual-expected))))
                if vacuum and np.any(seed[2:]):
                    for coarse, fine in zip(errors, errors[1:]):
                        self.assertGreater(coarse, 12*fine)
                        self.assertLess(coarse, 20*fine)
                np.testing.assert_allclose(actual, expected, rtol=3.e-10, atol=2.e-12)
                np.testing.assert_allclose(q, reference, rtol=3.e-10, atol=2.e-12)

    def test_relative_mode_survives_rounded_sector_equality(self):
        q = np.array([1.,1.,1.e-90,-2.e-90])
        out = np.empty((2,3))
        self.assertEqual(self.advance(self.matter,q,out,hi=.5), 0)
        np.testing.assert_array_equal(out[0],out[1])
        scaled = np.array([0.,0.,1.,-2.])
        for state in (q,scaled):
            self.assertEqual(self.advance(self.matter,state,out),0)
        np.testing.assert_allclose(q[2:]*1.e90, scaled[2:], rtol=2.e-13, atol=0)

    def test_density_sources_force_and_common_mode_is_closed(self):
        q = np.array([.1,0.,0.,0.])
        out = np.empty((2,3))
        self.assertEqual(self.advance(self.matter,q,out,hi=.5),0)
        np.testing.assert_allclose(out[:,2], .5*3*.5*.1)
        self.assertEqual(self.advance(self.matter,q,out),0)
        np.testing.assert_array_equal(q[2:],0.)
        np.testing.assert_array_equal(out[0],out[1])

    def test_momentum_at_zero_mobility(self):
        q = np.array([0.,0.,0.,1.])
        out = np.empty((2,3))
        self.assertEqual(self.advance(self.matter,q,out,lo=1.,hi=1.,vacuum=1.5),0)
        diff = out[0]-out[1]
        np.testing.assert_allclose(diff,[0.,0.,1.5*np.sqrt(1.5)],atol=1.e-14)
        self.assertEqual(q[3],1.)

    def test_split_and_failed_interval(self):
        q = self.start.copy()
        out = np.empty((2,3))
        mid = np.sqrt(.5*.8)
        self.assertEqual(self.advance(self.matter,q,out,hi=mid,steps=128),0)
        self.assertEqual(self.advance(self.matter,q,out,lo=mid,steps=128),0)
        full, end = self.start.copy(), out.copy()
        self.assertEqual(self.advance(self.matter,full,end),0)
        np.testing.assert_allclose(q,full,rtol=1.e-13,atol=1.e-14)
        np.testing.assert_allclose(out,end,rtol=1.e-13,atol=1.e-14)
        for kw,code in ((dict(hi=.4),1),(dict(steps=1),4),(dict(hi=1.,vacuum=6.),2)):
            previous, fields = q.copy(), out.copy()
            self.assertEqual(self.advance(self.matter,q,out,**kw),code)
            np.testing.assert_array_equal(previous,q)
            np.testing.assert_array_equal(fields,out)


if __name__ == "__main__":
    unittest.main()
