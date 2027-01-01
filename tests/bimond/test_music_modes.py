"""Small manufactured XYZ data with known phases, origin and mesh integrals."""
import sys
from pathlib import Path
import tempfile
import unittest
import struct
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from music_modes import read_periodic, decompose
from test_chart_fft import bind


class Music(unittest.TestCase):
    def test_reader(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"wnoise_0002.bin"
            a = np.arange(64,dtype="<f8").reshape(4,4,4)
            raw = struct.pack("<3i",4,4,4)+a.tobytes()
            path.write_bytes(raw)
            np.testing.assert_array_equal(read_periodic(path,4),a)
            for bad in (raw[:-1],raw+b"1",b"x"+raw[1:]):
                path.write_bytes(bad)
                with self.assertRaises(ValueError):
                    read_periodic(path,4)

    def test_coordinates(self):
        n, mesh = 16, 10
        offset = np.array([5,-7,1])
        x = (np.indices((n,n,n))+.5+offset[:,None,None,None])/n
        signal = np.full((n,n,n),.45)
        waves = [([1,-2,2],.7,-.2),([0,1,-2],-.2,.7),([0,0,1],.4,2.3)]
        for wave,amp,phi in waves:
            signal += amp*np.cos(2*np.pi*np.einsum("i,ijkl->jkl",wave,x)+phi)
        signal += .6*np.sin(2*np.pi*4*x[1])
        modes = decompose(signal,mesh,3,offset)
        self.assertEqual(len(modes.xyz),61)
        expected = np.zeros(61,dtype=complex)
        for wave,amp,phi in waves:
            match = np.all(modes.xyz==wave,axis=1)
            self.assertEqual(match.sum(),1)
            expected[match] = .5*amp*np.exp(1j*phi)
        np.testing.assert_allclose(modes.coefficient,expected,atol=4.e-16)
        xyz,ph,y = modes.attach({k:[k,-2,0,1] for k in modes.shell})
        np.testing.assert_allclose(y[:,1]*np.exp(1j*ph),-4*expected,atol=2.e-15)
        np.testing.assert_array_equal(y[:,2],0)
        np.testing.assert_allclose(y[:,0],modes.shell*y[:,3])
        # In the chosen test units mass=2, box=2 pi, a=1,
        # so the common count is -|m|^2 times the potential.
        xyz,ph,y = modes.attach({k:[-1/k,0,0,0] for k in modes.shell})
        result = np.empty((mesh,mesh,mesh,2,10))
        advance = bind()[1]
        self.assertEqual(advance(1.,1.,2.,0.,2*np.pi,mesh,len(ph),xyz,ph,1,y,result),0)
        coords = (np.indices((mesh,mesh,mesh))[::-1]+.5)/mesh
        count = np.zeros((mesh,mesh,mesh))
        for wave,amp,phi in waves:
            count += amp*np.prod(np.sinc(np.array(wave)/mesh))*np.cos(
                2*np.pi*np.einsum("i,ijkl->jkl",wave,coords)+phi)
        for s in range(2):
            np.testing.assert_allclose(result[...,s,0],count,atol=4.e-15,rtol=0)

    def test_rejections(self):
        cube = np.ones((8,8,8))
        for n,r in [(8,4),(10,4),(4,2),(6,0)]:
            with self.assertRaises(ValueError):
                decompose(cube,n,r)
        for bad in ({}, {1:[1,2,3]}, {1:[1,2,3,np.inf]}, {1:[0,1,2,1j]}):
            with self.assertRaises(ValueError):
                decompose(cube,6,1).attach(bad)
        cube[1,1,1]=np.nan
        with self.assertRaises(ValueError):
            decompose(cube,8,2)


if __name__=="__main__":
    unittest.main()
