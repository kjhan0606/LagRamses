"""Exercise signed source weights with analytic grid eigenmodes."""
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from check_fdm_first_force import check_force
from test_fdm_grafic_phase import stage_fixture


class FirstForceTest(unittest.TestCase):
    def test_two_sources(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            first, _ = stage_fixture(run)
            second = run / "output_00002/data_00002.h5"
            second.parent.mkdir()
            with h5py.File(first, "r+") as src, h5py.File(second, "w") as dst:
                src["header"].attrs["nstep_coarse"] = 0
                src.copy("header", dst)
                src.copy("amr", dst)
                dst["header"].attrs.update(nstep_coarse=1, time=-.99, aexp=.501)
                gravity = dst.create_group("gravity/level_3")
                x, y = [np.repeat(src[f"amr/level_3/xg_{i+1}"][:] * 8 - 1, 8)
                        + (np.arange(512) >> i) % 2 for i in range(2)]
                # q=pi/2 gives Laplacian -2/dx^2 and gradient amplitude 4/(3 dx).
                scale = -.5 * 1.5 * .3125 * .5 / 8**2
                p, q = np.pi * x / 2, np.pi * y / 2
                b, w = scale * (-.0625 * .2), scale * (.125 * .8)
                gravity["phi"] = .125 + b * np.sin(p) + w * np.cos(q)
                gravity["f_1"] = -b * (32/3) * np.cos(p)
                gravity["f_2"] = w * (32/3) * np.sin(q)
                gravity["f_3"] = np.zeros_like(x)
            result = check_force(run)
            for name in ("gas", "wave"):
                self.assertAlmostEqual(result[name + "_force_coefficient"], 1.)
            for field, factor in (("f_1", 0.), ("f_2", 2.), ("f_2", -1.), ("phi", 0.)):
                with h5py.File(second, "r+") as handle:
                    data = handle["gravity/level_3/" + field]
                    original = data[:]
                    data[:] = factor * original
                with self.assertRaisesRegex(ValueError, "gravity solve"):
                    check_force(run)
                with h5py.File(second, "r+") as handle:
                    handle["gravity/level_3/" + field][:] = original
