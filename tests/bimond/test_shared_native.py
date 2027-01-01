"""Small ABI and sign fixtures for the native shared-background scalar mode."""
import ctypes
import os
import unittest

import numpy as np


def bind(path):
    lib = ctypes.CDLL(str(path))
    mode = lib.bimond_shared_mode
    cells = lib.bimond_chart_fields_at
    integer = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    real = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    mode.argtypes = [ctypes.c_double]*5 + [ctypes.c_int, integer, ctypes.c_int, real, real]
    cells.argtypes = [ctypes.c_int]*3 + [integer]*2 + [real]*3
    mode.restype = cells.restype = ctypes.c_int
    return mode, cells


library = os.getenv("BIMOND_SHARED_LIB")


@unittest.skipUnless(library, "Set BIMOND_SHARED_LIB to the compiled library")
class Interface(unittest.TestCase):
    def setUp(self):
        self.mode, self.cells = bind(library)
        self.axis = np.array([1, 0, 0], np.int32)
        self.state = np.array([1., 2., 0., 0.])
        self.out = np.full((2, 3), -17.)

    def step(self, end=1., vac=0., steps=8):
        return self.mode(1., end, 3., vac, 2*np.pi/3, 8, self.axis, steps, self.state, self.out)

    def test_equal(self):
        self.assertEqual(self.step(), 0)
        np.testing.assert_allclose(self.out*(2*np.pi/3), [[2, 2, 3]]*2)

    def test_relative_sign(self):
        self.state[:] = [0., 0., 2., 4.]
        self.assertEqual(self.step(), 0)
        np.testing.assert_allclose((self.out[0]-self.out[1])*(2*np.pi/3), [-2/3, -4., -6.])

    def test_zero_mobility(self):
        self.state[:] = [0., 0., 0., 1.]
        self.assertEqual(self.step(vac=1.5), 0)
        diff = (self.out[0]-self.out[1])*(2*np.pi/3)
        np.testing.assert_allclose(diff, [0, 0, 1.5*np.sqrt(1.5)], atol=1.e-14)

    def test_no_partial_commit(self):
        original = self.state.copy()
        self.assertEqual(self.step(end=.5), 1)
        self.assertEqual(self.step(vac=1.5, end=1.2), 2)
        self.assertEqual(self.step(vac=3*(1+np.sqrt(3))/4), 2)
        self.assertEqual(self.step(end=2, steps=1), 4)
        self.assertEqual(self.step(end=np.inf), 1)
        self.axis[0] = 4
        self.assertEqual(self.step(), 1)
        self.axis[0] = 0
        self.assertEqual(self.step(), 1)
        np.testing.assert_array_equal(self.state, original)
        np.testing.assert_array_equal(self.out, -17.)

    def test_projection(self):
        self.assertEqual(self.step(), 0)
        cell = np.array([[0, 0, 0]], np.int32)
        fields = np.empty((1, 2, 10))
        self.assertEqual(self.cells(8, 1, 1, cell, self.axis, np.zeros(1), self.out, fields), 0)
        np.testing.assert_allclose(fields[0, :, 0], -8*np.sin(np.pi/4)*self.out[:, 0])
        np.testing.assert_allclose(fields[0, :, 1::3], np.sin(np.pi/4)*self.out)
        np.testing.assert_array_equal(fields[0, :, 2::3], 0.)
        np.testing.assert_array_equal(fields[0, :, 3::3], 0.)


if __name__ == "__main__":
    unittest.main()
