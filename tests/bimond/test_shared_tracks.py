"""Check the tracer clock, both force signs and preservation of free velocity."""
import ctypes
import os
import unittest

import numpy as np


def bind(lib):
    shared = ctypes.CDLL(str(lib))
    mode = shared.bimond_shared_mode
    tracks = shared.bimond_shared_tracks
    iv = np.ctypeslib.ndpointer(np.int32, shape=(3,), flags="C_CONTIGUOUS")
    state = np.ctypeslib.ndpointer(np.float64, shape=(4,), flags="C_CONTIGUOUS,WRITEABLE")
    amp = np.ctypeslib.ndpointer(np.float64, shape=(2, 3), flags="C_CONTIGUOUS,WRITEABLE")
    for func in (mode, tracks):
        func.argtypes = [ctypes.c_double]*5 + [ctypes.c_int, iv, ctypes.c_int, state, amp]
        func.restype = ctypes.c_int
    return mode, tracks


@unittest.skipUnless(os.getenv("BIMOND_SHARED_LIB"), "Build the shared scalar and field library")
class Tracers(unittest.TestCase):
    def setUp(self):
        self.mode, self.tracks = bind(os.environ["BIMOND_SHARED_LIB"])
        self.wave = np.array([1, -2, 2], np.int32)
        self.initial = np.array([.04, -.03, -.07, .015])
        self.data = np.array([[.11, .03, .1], [-.04, -.02, .2]])

    def advance(self, method, y, fields, start=.5, end=.8, steps=64, vacuum=0.):
        return method(start, end, 3., vacuum, 2*np.pi, 8, self.wave, steps, y, fields)

    def test_free_streaming(self):
        # The independent solution is the integral of da/(a^3 H).
        q = self.data.copy()
        self.assertEqual(self.advance(self.tracks, np.zeros(4), q), 0)
        dt = 2*(1/np.sqrt(.5)-1/np.sqrt(.8))
        np.testing.assert_allclose(q[:, 0], self.data[:, 0]+dt*self.data[:, 1], rtol=1.e-10)
        np.testing.assert_array_equal(q[:, 1], self.data[:, 1])
        np.testing.assert_array_equal(q[:, 2], 0.)

    def test_separate_trajectories(self):
        # The relative mobility changes sign within this interval at a^3=5/12.
        for vacuum in (0., 3.6):
            y = self.initial.copy()
            baseline = self.data.copy()
            self.assertEqual(self.advance(self.mode, y, baseline, end=.5, vacuum=vacuum), 0)
            expected = baseline.copy()
            self.assertEqual(self.advance(self.mode, y, expected, vacuum=vacuum, steps=2048), 0)
            errors = []
            for steps in (128, 256, 512):
                trial, q = self.initial.copy(), baseline.copy()
                self.assertEqual(self.advance(self.tracks, trial, q, vacuum=vacuum, steps=steps), 0)
                errors.append(np.max(abs(q-expected)))
            self.assertLess(errors[-1], 1.e-8)
            self.assertLess(errors[-1], errors[0]/100)
            # Perturb a single tracer independently of the metric.
            other = baseline.copy()
            other[1, 0] += .125
            second = self.initial.copy()
            self.assertEqual(self.advance(self.tracks, second, other, vacuum=vacuum, steps=512), 0)
            np.testing.assert_array_equal(second, trial)
            np.testing.assert_allclose(other-q, [[0.,0.,0.],[.125,0.,0.]], rtol=0., atol=1.e-14)

    def test_split_and_rollback(self):
        q, state = self.data.copy(), self.initial.copy()
        mid = np.sqrt(.5*.8)
        self.assertEqual(self.advance(self.tracks, state, q, end=mid, steps=32), 0)
        self.assertEqual(self.advance(self.tracks, state, q, start=mid, steps=32), 0)
        whole, y = self.data.copy(), self.initial.copy()
        self.assertEqual(self.advance(self.tracks, y, whole), 0)
        np.testing.assert_allclose(q, whole, rtol=1.e-13, atol=1.e-14)
        np.testing.assert_allclose(state, y, rtol=1.e-13, atol=1.e-14)
        for kw, code in ((dict(steps=1), 4), (dict(vacuum=6., end=1.), 2),
                         (dict(end=.4), 1)):
            old = q.copy()
            saved = state.copy()
            self.assertEqual(self.advance(self.tracks, state, q, **kw), code)
            np.testing.assert_array_equal(old, q)
            np.testing.assert_array_equal(saved, state)


if __name__ == "__main__":
    unittest.main()
