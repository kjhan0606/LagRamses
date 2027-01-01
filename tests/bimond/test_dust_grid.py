"""Independent checks of the pressureless, zero-vacuum propagation."""
import ctypes
import os
from pathlib import Path
import unittest

import numpy as np

import test_chart_fft
import test_shared_matter


def bind():
    lib = ctypes.CDLL(str(Path("chart.so").resolve()))
    scalar = lib.bimond_dust_matter
    grid = lib.bimond_dust_grid
    i = ctypes.c_int
    iv = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    rv = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    scalar.argtypes = [ctypes.c_double]*4+[i,iv,rv,rv]
    grid.argtypes = [ctypes.c_double]*4+[i,i,iv,rv,rv,rv]
    return scalar, grid


@unittest.skipUnless(os.getenv("BIMOND_GRID_TEST")=="1","Build chart.so and direct.so first")
class Dust(unittest.TestCase):
    def setUp(self):
        self.scalar,self.grid = bind()
        _,self.rk = test_shared_matter.bind(Path("chart.so").resolve())
        self.project,_,_,self.direct = test_chart_fft.bind()
        self.wave = np.array([[1,0,0],[0,-1,2],[-1,1,1],[3,1,0]],np.int32)
        self.phase = np.array([.1,.2,-.5,.7])
        self.q = np.random.default_rng(451).normal(size=(4,4))
        self.fields = np.full((8,8,8,2,10),-12.)

    def advance(self,a,b):
        return self.grid(a,b,3.,2*np.pi,8,4,self.wave,self.phase,self.q,self.fields)

    def test_both_independent_solutions(self):
        for box in (2*np.pi,200*np.pi):
            for state in [*np.eye(4),*self.q]:
                q,r = state.copy(),state.copy()
                amp,ref = np.zeros((2,2,3))
                self.assertEqual(self.scalar(.25,.9,3.,box,8,self.wave[1],q,amp),0)
                self.assertEqual(self.rk(.25,.9,3.,0.,box,8,self.wave[1],4096,r,ref),0)
                np.testing.assert_allclose(q,r,rtol=3e-11,atol=2e-11)
                np.testing.assert_allclose(amp,ref,rtol=3e-11,atol=2e-11)

    def test_small_step(self):
        # At k=1e-6 the term involving cosh and sinh would lose precision.
        box = 2*np.pi*1.e6
        q = np.array([0.,0.,1.,0.])
        output = np.empty((2,3))
        self.assertEqual(self.scalar(.5,.50000001,3.,box,8,self.wave[0],q,output),0)
        self.assertAlmostEqual(q[3]/(-1.e-12*np.sqrt(.5)*(.50000001-.5)),1.,places=7)

    def test_restarted_grid_and_face_flux(self):
        original = self.q.copy()
        self.assertEqual(self.advance(.25,.25),0)
        np.testing.assert_array_equal(original,self.q)
        self.assertEqual(self.advance(.25,.4),0)
        self.assertEqual(self.advance(.4,.9),0)
        endpoint, full = self.q.copy(), self.fields.copy()
        self.q = original.copy()
        self.assertEqual(self.advance(.25,.9),0)
        np.testing.assert_allclose(self.q,endpoint,rtol=2e-13,atol=2e-13)
        np.testing.assert_allclose(self.fields,full,rtol=2e-12,atol=3e-12)
        div = sum(8*(full[...,1+j]-np.roll(full[...,1+j],1,axis=2-j)) for j in range(3))
        np.testing.assert_allclose(full[...,0],-div,atol=2.e-12)
        amp = np.empty((4,2,3))
        for mode,y,z in zip(self.wave,original,amp,strict=True):
            self.assertEqual(self.rk(.25,.9,3.,0.,2*np.pi,8,mode,4096,y,z),0)
        xyz = np.indices((8,)*3,dtype=np.int32)[::-1].reshape(3,-1).T.copy()
        expected = np.empty_like(full)
        self.assertEqual(self.direct(8,8**3,4,xyz,self.wave,self.phase,amp,expected),0)
        np.testing.assert_allclose(full,expected,rtol=3e-11,atol=2e-10)

    def test_scaled_large_gain(self):
        # Delta x = 720. A single call to cosh(720) would overflow.
        # Choose the growing exponential solution D=constant*exp(x)/x.
        k = 360.
        q = np.array([0.,0.,-1.e-300,0.])
        # D=-k*box*q[2], W=box*q[3], x0=2*k.
        q[3] = -q[2]*k*(1-1/(2*k))
        amp = np.empty((2,3))
        self.assertEqual(self.scalar(1.,4.,3.,2*np.pi/k,8,self.wave[0],q,amp),0)
        expected = -(.5e-150*np.exp(360))*(1.e-150*np.exp(360))
        np.testing.assert_allclose(q[2],expected,rtol=5e-13,atol=0)

    def test_long_wave_limit(self):
        # Large terms in the potential cancel. Check the finite result
        # independently by evolving through a second scale factor.
        q = np.array([.1,-.4,.3,1.])
        split = q.copy()
        a,b = np.zeros((2,2,3))
        for lo,hi,vec,out in ((.25,.9,q,a),(.25,.49,split,b),(.49,.9,split,b)):
            self.assertEqual(self.scalar(lo,hi,3.,2*np.pi*1e10,8,self.wave[0],vec,out),0)
        np.testing.assert_allclose(q,split,rtol=1e-13,atol=2e-14)
        np.testing.assert_allclose(a,b,rtol=1e-13,atol=2e-14)
        np.testing.assert_allclose(q[2:], [.3-2*(2-1/np.sqrt(.9)),1.],atol=1e-14,rtol=0)

    def test_atomic_rejection(self):
        original=self.q.copy()
        self.wave[-1,1]=4
        self.assertEqual(self.advance(.25,.9),1)
        np.testing.assert_array_equal(self.q,original)
        np.testing.assert_array_equal(self.fields,-12.)
        self.wave[-1,1]=0
        self.assertEqual(self.advance(.25,1.e7),3)
        np.testing.assert_array_equal(self.q,original)
        np.testing.assert_array_equal(self.fields,-12.)
