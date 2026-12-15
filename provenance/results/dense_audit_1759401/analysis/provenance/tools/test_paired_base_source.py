from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from paired_base_source import audit,deposit,poisson,sources
from paired_parent_ic import store


class Source(unittest.TestCase):
    def test_periodic(self):
        grid = deposit(np.array([[1.,.5/16,.5/16]]),np.array([1.]))
        self.assertEqual(grid[0,0,0],2048)
        self.assertEqual(grid[-1,0,0],2048)
        self.assertEqual(grid.sum(),4096)

    def test_centroid_and_poisson(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for lev in (4,5):
                n = 2**lev
                folder = root/f"ic{lev}"
                folder.mkdir()
                delta = np.zeros((n,)*3)
                if lev==5:
                    # Each parent receives the same mass with a shift of 1/16 base cell.
                    delta[12:20,12:20,12:20:2] = -.25
                    delta[12:20,12:20,13:20:2] = .25
                store(folder/"ic_deltab",delta,.315)
                for axis in "xyz":
                    store(folder/("ic_posc"+axis),np.zeros_like(delta),.315)
            gas,cold = sources(root)
            fb = float(np.float32(.0493017))/float(np.float32(.315))
            expected = np.full((16,)*3,fb)
            expected[6,6:10,6:10] -= fb/16
            expected[10,6:10,6:10] += fb/16
            np.testing.assert_allclose(gas,expected,rtol=0,atol=1e-14)
            self.assertAlmostEqual(cold.mean(),1-fb)
            rho = gas+cold
            result = audit(root,rho)
            self.assertAlmostEqual(result["deposited_mass"],1.)
            with self.assertRaisesRegex(ValueError,"deposition"):
                audit(root,rho+1e-5)
            eig = -4*16**2*np.sin(np.pi*np.fft.fftfreq(16))**2
            denom = eig[:,None,None]+eig[None,:,None]+eig[None,None,:]
            denom[0,0,0] = 1
            phi = np.fft.ifftn(np.fft.fftn(rho-rho.mean())/denom).real*1.5*float(np.float32(.315))*.02
            self.assertLess(poisson(phi+.0001,rho,.02),1.e-10)
            with self.assertRaisesRegex(ValueError,"Poisson"):
                poisson(phi*1.1,rho,.02)
