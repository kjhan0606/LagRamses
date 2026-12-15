import unittest
import numpy as np

from lcdm_g434_registration import diagnose


class Registration(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(434)
        self.k = rng.normal(size=(3, 200))
        self.g = rng.normal(size=200) + 1j*rng.normal(size=200)
        self.w = rng.integers(1, 3, len(self.g))
        self.v = 1j*self.k*self.g / np.sum(self.k**2, axis=0)

    def measure(self, v):
        return diagnose(self.g, v, self.k, self.w, .1)

    def test_subcell_displacement_with_positive_cross_power(self):
        shift = np.array([.4, -.1, .25])
        v = self.v*np.exp(-.1j*(shift @ self.k))
        result = self.measure(v)
        self.assertGreater(result["phase_cosine"], .9)
        self.assertAlmostEqual(result["corrected_phase_cosine"], 1.)
        np.testing.assert_allclose(result["shift_parent_cells_xyz"], shift, atol=1e-12)
        self.assertLess(result["transverse_power_fraction"], 1e-26)

    def test_divergence_free_contamination(self):
        transverse = np.cross(self.k.T, [0., 1., 0.]).T
        a = np.sum(self.w*abs(self.v)**2)
        b = np.sum(self.w*abs(transverse)**2)
        altered = self.v + transverse*np.sqrt(a/b)
        np.testing.assert_allclose(np.sum(altered*self.k, axis=0), 1j*self.g)
        result = self.measure(altered)
        self.assertAlmostEqual(result["transverse_power_fraction"], .5)
        np.testing.assert_allclose(result["shift_parent_cells_xyz"], 0., atol=1e-12)

    def test_reversal_and_common_offset(self):
        self.assertAlmostEqual(self.measure(-self.v)["weight_outside_half_pi"], 1.)
        phase = np.exp(1j*self.k[0])
        self.g *= phase
        result = self.measure(self.v*phase)
        np.testing.assert_allclose(result["shift_parent_cells_xyz"], 0., atol=1e-12)

    def test_unidentifiable(self):
        with self.assertRaises(ValueError):
            self.measure(self.v*0)
        self.k[1:] = 0
        with self.assertRaisesRegex(ValueError, "directional"):
            self.measure(self.v)

    def test_grafic_xyz_and_fourier_sign(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        from scipy.io import FortranFile
        import lcdm_g434_registration as registration
        import lcdm_g434_mode_pairs as modes
        n = 16
        edges = np.array([1, 2, 4])
        gas = np.random.default_rng(49).normal(size=(n,n,n))
        k = 2*np.pi*np.fft.fftfreq(n, d=modes.BOX/n)
        kz, ky, kx = np.meshgrid(k, k, k, indexing="ij")
        k2 = kx**2 + ky**2 + kz**2
        k2[0,0,0] = 1.
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)/"ics/level_008"
            folder.mkdir(parents=True)
            def write(name, data):
                with FortranFile(folder/name, "w") as f:
                    f.write_record(np.array([n]*3,"<i4"), np.array(
                        [modes.BOX/.6736/n,0,0,0,.01,.315,.685,67.36,.0493017],"<f4"))
                    for plane in data:
                        f.write_record(plane.astype("<f4"))
            write("ic_deltab",gas)
            for axis, q in zip("xyz", (kx,ky,kz)):
                field = np.fft.ifftn(1j*q*np.fft.fftn(gas)/k2).real
                for prefix, dim in zip(("ic_posc","ic_velc","ic_velb"), (2,1,0)):
                    write(prefix+axis, np.roll(field,1,axis=dim))
            with patch.multiple(modes,N=n,EDGES=edges), patch.multiple(registration,N=n,EDGES=edges):
                report = registration.run(Path(tmp))
        for row in report["shells"]:
            for prefix, expected in zip(("ic_posc","ic_velc","ic_velb"), np.eye(3)):
                np.testing.assert_allclose(row[prefix]["shift_parent_cells_xyz"],expected,atol=1.e-6)
