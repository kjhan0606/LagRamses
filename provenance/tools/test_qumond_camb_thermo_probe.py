"""Small exact Fourier cubes only. No transfer solve or generated ICs."""
import unittest
import numpy as np

from qumond_camb_thermo_probe import H, lattice_shells, lattice_comparison


class ZoomTransfer(unittest.TestCase):
    def test_counts(self):
        for n in (2,6,10,16):
            k,m = lattice_shells(n,.125)
            freq = np.fft.fftfreq(n)*n
            radii = np.sum(np.square(np.meshgrid(freq,freq,freq)),axis=0)
            r,c = np.unique(np.rint(radii),return_counts=True)
            np.testing.assert_allclose(k,2*np.pi*np.sqrt(r[1:])/(n*.125))
            np.testing.assert_array_equal(m,c[1:])

    def test_signed_and_positive(self):
        k,_ = lattice_shells(8,.25)
        x = np.geomspace(.5,30,13)
        base = np.column_stack((x**-1.,np.log(x/4)))
        data = {name:dict(q_Mpc_inv=x*H,transfer=base*factor)
                for name,factor in (("coarse_fixed",[2.,-1.]),("fine",1.),("fine_tighter",1.))}
        def run():
            return lattice_comparison(data,[5.,10.,k[-1]],n=8,pitch=.25)["bands"]
        rows = run()
        self.assertEqual(sum(b["modes"] for b in rows),511)
        for row in rows:
            self.assertAlmostEqual(row["sampling"]["density"]["rms_ratio"],2.)
            for field in ("convergence","speed_fourier_norm"):
                stats = row["sampling"][field]
                self.assertAlmostEqual(stats["correlation"],-1.)
                self.assertAlmostEqual(stats["residual_over_reference_rms"],2.)
                self.assertAlmostEqual(stats["opposite_sign_reference_power_fraction"],1.)
                self.assertEqual(row["tolerance"][field]["residual_over_reference_rms"],0.)
        data["fine"]["q_Mpc_inv"] = x*.6*H
        with self.assertRaisesRegex(ValueError,"support"):
            run()

    def test_direct_weighted_cube(self):
        n,pitch = 10,.25
        freq = 2*np.pi*np.fft.fftfreq(n,d=pitch)
        k = np.sqrt(np.sum(np.square(np.meshgrid(freq,freq,freq)),axis=0)).ravel()[1:]
        data = {}
        for name,size in (("coarse_fixed",11),("fine",21),("fine_tighter",21)):
            x = np.geomspace(1.,30.,size)
            y = np.log(x/3) if size==11 else np.log(x/6)
            data[name] = dict(q_Mpc_inv=x*H,transfer=np.column_stack((x,y)))
        row, = lattice_comparison(data,[k.max()],n=n,pitch=pitch)["bands"]
        for name,power in (("convergence",.965),("speed_fourier_norm",-1.035)):
            w = k**power
            expected = np.sqrt(np.sum(w)*np.log(2.)**2/np.sum(w*np.log(k/6)**2))
            self.assertAlmostEqual(row["sampling"][name]["residual_over_reference_rms"],expected)
