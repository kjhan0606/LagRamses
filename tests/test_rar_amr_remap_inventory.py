"""Check conservation through simultaneous refinement and coarsening."""

from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "provenance/tools"))
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS
from rar_amr_remap_inventory import compare


def write_remap_snapshot(path, refined_child, *, time=.125, transfer_between_regions=False):
    """One base oct, one refined cell, and an exactly conservative child gradient."""
    with h5py.File(path, "w") as handle:
        header = handle.create_group("header")
        header.attrs.update(time=time, aexp=.02, boxlen=1., levelmin=1, nlevelmax=2, nboundary=0)
        vector = np.array([1., .125, -.25, .375, 2., .0625])
        coarse_state = (1 + np.arange(8))[:, None] * vector
        fine_state = coarse_state[refined_child] + (2 * CHILD_BITS[:, 0, None] - 1) * vector / 16
        if transfer_between_regions:
            fine_state[0, 0] += .125
            coarse_state[6, 0] -= .125 / 8

        for level, centre, state in ((1, np.full(3, .5), coarse_state),
                                     (2, (CHILD_BITS[refined_child] + .5) / 2, fine_state)):
            amr = handle.create_group(f"amr/level_{level}")
            flags = np.zeros(8, dtype=int)
            if level == 1:
                flags[refined_child] = 1
            amr["son_flag"] = flags
            for axis, value in enumerate(centre, start=1):
                amr[f"xg_{axis}"] = [value]
            hydro = handle.create_group(f"hydro/level_{level}")
            for field, values in enumerate(state.T, start=1):
                hydro[f"uold_{field}"] = values


class AmrRemapInventoryTest(unittest.TestCase):
    def test_local_conservation_is_stronger_than_global_conservation(self):
        with tempfile.TemporaryDirectory() as directory:
            before, after, biased, late = [Path(directory) / name for name in
                                           ("before.h5", "after.h5", "biased.h5", "late.h5")]
            write_remap_snapshot(before, 0)
            write_remap_snapshot(after, 1)
            write_remap_snapshot(biased, 1, transfer_between_regions=True)
            write_remap_snapshot(late, 1, time=.126)
            report = compare(before, after)
            self.assertEqual((report["leaves_before"], report["leaves_after"], report["unchanged_leaf_keys"]),
                             (15, 15, 6))
            self.assertEqual(report["common_regions"], 8)
            for field in report["fields"].values():
                self.assertEqual(field["sum_local_absolute_changes_code"], 0.)
            mass = compare(before, biased)["fields"]["uold_1"]
            self.assertEqual(mass["total_change_code"], 0.)
            self.assertEqual(mass["sum_local_absolute_changes_code"], 2 * .125 / 64)
            with self.assertRaisesRegex(ValueError, "same physical epoch"):
                compare(before, late)


if __name__ == "__main__":
    unittest.main()
