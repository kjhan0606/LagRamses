"""Synthetic uniform waves with independent phase and clock checks."""
import json
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from check_fdm_wave_step import assess, propagate, read_step
from test_fdm_grafic_phase import stage_fixture


class WaveStep(unittest.TestCase):
    def test_free_mode_signed_rotation(self):
        x = np.indices((8,)*3)[0]
        mode = np.exp(1j*np.pi*x/2)
        initial = 1 + .25*mode
        phi = np.zeros_like(x)
        # k dx = pi/2 gives Laplacian -128 in a unit box.
        for elapsed, previous in ((.01, 0.), (.035, .01), (.002, .035)):
            expected = 1 + .25*mode*np.exp(-64j*.2*elapsed)
            np.testing.assert_allclose(propagate(initial,phi,elapsed,.2), expected, atol=1e-14)
            report = assess(initial,expected*np.exp(.3j),phi,elapsed,previous,.2)
            self.assertEqual(report["clock"], "elapsed_interval")
            lagged = 1 + .25*mode*np.exp(-64j*.2*previous)
            self.assertEqual(assess(initial,lagged,phi,elapsed,previous,.2)["clock"],"previous_interval")
            with self.assertRaisesRegex(ValueError, "Neither"):
                assess(initial,1 + .25*mode*np.exp(64j*.2*elapsed),phi,elapsed,previous,.2)
            with self.assertRaisesRegex(ValueError, "nonconservative"):
                assess(initial,1.01*expected,phi,elapsed,previous,.2)

    def test_signed_kick_and_hdf5_clocks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path, _ = stage_fixture(root)
            (root/"summary.json").write_text(json.dumps(dict(mesh=8,hbar_code=.2)))
            second = root/"output_00002/data_00002.h5"
            second.parent.mkdir()
            with h5py.File(path,"r+") as first, h5py.File(second,"w") as end:
                first["header"].attrs.update(nstep_coarse=0,dtnew=[0.]*3,dtold=[0.]*3)
                first.copy("header",end)
                first.copy("amr",end)
                end["header"].attrs.update(nstep_coarse=1,time=-.99,dtnew=[0.,0.,.01])
                g = first["gravity/level_3"]
                g["psi_re"][:] = 1.
                g["psi_im"][:] = 0.
                g["phi"] = np.zeros(512)
                # Constant input and alternating kick, then a half drift on the Nyquist mode.
                sign = (-1.)**np.arange(512)
                out = end.create_group("gravity/level_3")
                out["phi"] = 2*sign
                final = np.cos(.1)-1j*np.sin(.1)*sign*np.exp(-64j*.2*.01)
                out["psi_re"],out["psi_im"] = final.real,final.imag
            self.assertEqual(read_step(root)["clock"],"elapsed_interval")
            with h5py.File(second,"r+") as end:
                end["header"].attrs["dtnew"] = [.01]*2+[.02]
            with self.assertRaisesRegex(ValueError,"clocks"):
                read_step(root)
