"""Small exact Fourier cubes only. No transfer solve or generated ICs."""
import unittest
import json
import re
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import qumond_camb_thermo_probe as probe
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

    def test_enclosing_grids(self):
        log = Path(__file__).resolve().parents[1] / "results/lcdm_g434_enclosing_z99_1746560/convolution_grids.txt"
        lines = log.read_text().splitlines()
        rows = [(int(re.search(r"level\s+(\d+)", line)[1]),
                 tuple(map(int, grid.split("(")[1].split(")")[0].split(","))))
                for line, grid in zip(lines[::2], lines[1::2])]
        _, _, edges = probe.profile_settings("zoom99")
        def check(data, bands, *, n, pitch):
            self.assertAlmostEqual(bands[-1], np.sqrt(3)*np.pi/pitch)
            return (n,)*3
        with patch.object(probe, "lattice_comparison", side_effect=check):
            grids = probe.enclosing_lattices({}, edges)
        self.assertEqual(rows, [(level, grids[str(level)]) for level in range(8,13)]*4)

    def test_epoch(self):
        self.assertEqual([probe.target_epoch(p) for p in ("parent","zoom","zoom99")], [49,49,99])
        cases, q, _ = probe.profile_settings("zoom99")
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for case, (sampling, kmax, boost) in cases.items():
                run = root / case
                run.mkdir()
                settings = dict(H_km_s_Mpc=16000, case=case, profile="zoom99", redshift=99, k_per_logint=sampling,
                                requested_kmax_Mpc_inv=kmax, integration_tolerance_boost=boost,
                                init_vars_maxq_Mpc_inv=q)
                (run/"settings.json").write_text(json.dumps(settings))
                np.savez(run/"samples.npz", redshift=99)
            np.savez(run/"samples.npz", redshift=49)
            with self.assertRaisesRegex(ValueError, "epoch mismatch"):
                probe.compare("zoom99", root)
            np.savez(run/"samples.npz", redshift=99)
            with patch.object(probe, "lcdm_reference", return_value={}), patch.object(probe, "lcdm_hubble99", return_value=38000):
                with patch.object(probe, "compare_pair", return_value={}), \
                        patch.object(probe, "enclosing_lattices", return_value={}) as grids:
                    probe.compare("zoom99", root)
                    grids.assert_called_once()
            settings["redshift"] = 49
            (run/"settings.json").write_text(json.dumps(settings))
            with self.assertRaisesRegex(ValueError, "wrong parameters"):
                probe.compare("zoom99", root)

    def test_background_conversion(self):
        k, _ = lattice_shells(8, .25)
        x = np.geomspace(.5, 30, 13)
        data = {key:dict(q_Mpc_inv=x*H, transfer=np.column_stack((x, -x)))
                for key in ("fine", "fine_tighter", "coarse_fixed", "lcdm")}
        data["fine_tighter"]["H_km_s_Mpc"] = 16000.
        data["lcdm"]["H_km_s_Mpc"] = 40000.
        data["lcdm"]["transfer"] *= [-2., .5]
        row, = lattice_comparison(data, [k[-1]], n=8, pitch=.25)["bands"]
        stats = row["baryon_gr_over_lcdm"]
        self.assertAlmostEqual(stats["density"]["rms_ratio"], .5)
        self.assertAlmostEqual(stats["density"]["correlation"], -1.)
        self.assertAlmostEqual(stats["convergence"]["rms_ratio"], 2.)
        self.assertAlmostEqual(stats["speed_fourier_norm"]["rms_ratio"], .8)
        self.assertAlmostEqual(stats["speed_fourier_norm"]["residual_over_reference_rms"], .2)
        self.assertAlmostEqual(row["tolerance"]["speed_fourier_norm"]["rms_ratio"], 1.)

    def test_reference(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "lcdm_z99.dat"
            path.write_bytes(b"wrong epoch")
            with self.assertRaisesRegex(ValueError, "checksum"):
                probe.lcdm_reference(path)
            table = np.arange(1748*13).reshape(1748,13)
            np.savetxt(path, table, fmt="%d")
            with patch.object(probe, "LCDM_SHA", probe.hashlib.sha256(path.read_bytes()).hexdigest()):
                ref = probe.lcdm_reference(path)
            np.testing.assert_array_equal(ref["q_Mpc_inv"], table[:,0]*H)
            np.testing.assert_array_equal(ref["transfer"], table[:,[2,11]])
