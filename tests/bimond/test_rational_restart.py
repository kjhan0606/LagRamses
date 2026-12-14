"""Synthetic checkpoint mutations and comparisons, independent of Slurm."""
from pathlib import Path
import shutil
import tempfile
import unittest

import h5py
import numpy as np

from verify_restart import prepare_full, prepare_resumes, compare_step


def snapshot(case, step):
    directory = case/f"output_{step:05d}"
    directory.mkdir()
    file = directory/f"data_{step:05d}.h5"
    with h5py.File(file, "w") as h:
        h.create_group("header").attrs.update(
            bimond_enabled=[1], bimond_nr_schema=[2], nstep_coarse=[step],
            time=[.01*step], levelmin=[4])
        p = h.create_group("particles")
        p["identity"] = np.arange(8192)+1
        p["ptypep"] = np.tile([1, 30], 4096)
        p["mass"] = np.ones(8192)
        g = h.create_group("gravity/level_4")
        grid = h.create_group("amr/level_4")
        for i, coord in enumerate(np.indices((8,)*3), 1):
            grid[f"xg_{i}"] = (coord.ravel()+.5)/8
            for prefix in ("x_", "v_"):
                p[prefix+str(i)] = np.zeros(8192)
            for prefix in ("f_", "bimond_f_twin_"):
                g[prefix+str(i)] = np.ones(4096)
        for name in ("phi", "bimond_phi_twin", "bimond_phi_difference",
                     "bimond_rho_ordinary", "bimond_rho_twin"):
            g[name] = np.ones(4096)
    return file


class Restart(unittest.TestCase):
    def test_isolated_identity_mutations(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prepare_full(root, Path(__file__).with_name("source_template.nml"), rational=True)
            self.assertIn("bimond_rational=.true.", (root/"full/effective.nml").read_text())
            original = snapshot(root/"full", 2)
            prepare_resumes(root, rational=True)
            for name in ("full", "resume", "old_schema", "missing_identity", "wrapped_tag", "wrong_a0"):
                with h5py.File(root/name/original.relative_to(root/"full")) as h:
                    attrs = h["header"].attrs
                    self.assertEqual(attrs["bimond_nr_schema"].item(), 1 if name=="old_schema" else 2)
                    self.assertEqual("bimond_enabled" in attrs, name!="missing_identity")
                    self.assertEqual(h["particles/ptypep"][1], 286 if name=="wrapped_tag" else 30)
                text = (root/name/"effective.nml").read_text()
                self.assertEqual("a0_mond=1.3d-8" in text, name=="wrong_a0")
                self.assertEqual("nrestart=2" in text, name!="full")

    def test_transient_error_and_wrong_schema(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"full").mkdir()
            first = snapshot(root/"full", 3)
            last = snapshot(root/"full", 4)
            shutil.copytree(root/"full", root/"resume")
            for step in (3, 4):
                self.assertTrue(compare_step(root, step, 2)["passed"])
            with h5py.File(root/"resume"/first.relative_to(root/"full"), "r+") as h:
                h["gravity/level_4/bimond_f_twin_2"][100] = np.nan
            with self.assertRaises(AssertionError):
                compare_step(root, 3, 2)
            self.assertTrue(compare_step(root, 4, 2)["passed"])
            with h5py.File(last, "r+") as h:
                h["header"].attrs.modify("bimond_nr_schema", [1])
            with self.assertRaises(AssertionError):
                compare_step(root, 4, 2)
