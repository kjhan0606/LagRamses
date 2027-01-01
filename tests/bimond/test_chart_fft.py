"""Synthetic Fourier reconstruction checks. No assumed primordial spectrum."""
import ctypes
import os
from pathlib import Path
import unittest

import numpy as np


def bind():
    fft = ctypes.CDLL(str(Path("chart.so").resolve()))
    ref = ctypes.CDLL(str(Path("direct.so").resolve()))
    i = ctypes.c_int
    iv = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    rv = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    timing = [ctypes.c_double]*5
    project, run = fft.bimond_chart_grid, fft.bimond_shared_grid
    single, direct = fft.bimond_shared_mode, ref.bimond_chart_fields_at
    project.argtypes = [i,i,iv,rv,rv,rv]
    run.argtypes = timing+[i,i,iv,rv,i,rv,rv]
    single.argtypes = timing+[i,iv,i,rv,rv]
    direct.argtypes = [i,i,i,iv,iv,rv,rv,rv]
    return project, run, single, direct


@unittest.skipUnless(os.getenv("BIMOND_GRID_TEST") == "1", "Build chart.so and direct.so first")
class Grid(unittest.TestCase):
    def setUp(self):
        self.project, self.run_grid, self.mode, self.direct = bind()
        self.wave = np.array([[1,0,0],[0,-2,0],[-1,2,3],[1,-2,-3],[1,0,0]], np.int32)
        self.phase = np.array([.1, -.6, .3, -.2, .57])
        rng = np.random.default_rng(451)
        self.amp = rng.normal(size=(len(self.wave),2,3))
        self.y = rng.normal(size=(len(self.wave),4))
        self.n = 8

    def synth(self, n):
        grid = np.empty((n,n,n,2,10))
        self.assertEqual(self.project(n,len(self.wave),self.wave,self.phase,self.amp,grid),0)
        return grid

    def reference(self, n):
        xyz = np.indices((n,)*3,dtype=np.int32)[::-1].reshape(3,-1).T.copy()
        grid = np.empty((n,n,n,2,10))
        self.assertEqual(self.direct(n,n**3,len(self.wave),xyz,self.wave,self.phase,self.amp,grid),0)
        return grid

    def test_signed_modes_and_phase(self):
        for n in (7,8,13):
            np.testing.assert_allclose(self.synth(n),self.reference(n),rtol=1.e-12,atol=2.e-13)

    def test_sector_isolation(self):
        self.amp[:,1,:] *= 1.e-15
        np.testing.assert_allclose(self.synth(9)[...,1,:],self.reference(9)[...,1,:],
                                   atol=2.e-28,rtol=1.e-12)
        self.amp[:,1,:] = 0.
        np.testing.assert_array_equal(self.synth(9)[...,1,:],0.)

    def test_flux_and_restriction(self):
        low, high = self.synth(8), self.synth(16)
        np.testing.assert_allclose(high.mean(axis=(0,1,2)),0.,atol=2.e-13)
        div = sum(16*(high[...,1+j]-np.roll(high[...,1+j],1,axis=2-j)) for j in range(3))
        np.testing.assert_allclose(high[...,0],-div,atol=3.e-13)
        for slot in range(10):
            part = [slice(None)]*7
            if slot:
                part[5-2*((slot-1)%3)] = slice(1,2)
            avg = high[...,slot].reshape(8,2,8,2,8,2,2)[tuple(part)].mean(axis=(1,3,5))
            np.testing.assert_allclose(low[...,slot],avg,atol=2.e-13)

    def test_evolution(self):
        state = self.y.copy()
        for start,end in ((.5,.5),(.5,.51),(.51,.53)):
            timing = [start,end,3.,.1,2*np.pi]
            grid = np.empty((8,8,8,2,10))
            self.assertEqual(self.run_grid(*timing,8,5,self.wave,self.phase,16,state,grid),0)
            for j in range(5):
                self.assertEqual(self.mode(*timing,8,self.wave[j],16,self.y[j],self.amp[j]),0)
            np.testing.assert_array_equal(state,self.y)
            np.testing.assert_allclose(grid,self.reference(8),rtol=1.e-12,atol=3.e-13)

    def test_reject(self):
        grid = np.full((8,8,8,2,10), -5.)
        old = self.y.copy()
        args = (8,5,self.wave,self.phase,16,self.y,grid)
        self.assertEqual(self.run_grid(.9,1.1,3.,2.,1.,*args),2)
        self.wave[-1,2] = -4
        self.assertEqual(self.run_grid(.5,.51,3.,0.,1.,*args),1)
        self.assertEqual(self.project(8,5,self.wave,self.phase,self.amp,grid),1)
        self.wave[-1,2] = 0
        self.phase[2] = np.nan
        self.assertEqual(self.run_grid(.5,.51,3.,0.,1.,*args),1)
        np.testing.assert_array_equal(self.y,old)
        np.testing.assert_array_equal(grid,-5.)


if __name__ == "__main__":
    unittest.main()
