"""Small synthetic streams. No simulation data or scheduler access."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from g451_well_native import refresh
from g451_well_replay import cleanup, compare, evaluate, prepare, select, write


class Streams(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.mask = np.zeros((2, 3, 4), bool)
        self.mask.flat[[1, 20]] = True
        self.field = np.zeros((*self.mask.shape, 11))
        self.field[self.mask] = [2, 1, 0, 0, 3, .25, -4, 1, 2, 3, 1]
        self.old = np.array([[i, -4, 1, 2, 3, 2, 1, 0, 0, 3.25] for i in (20, 1)], float)
        self.new = self.old.copy()
        self.new[:, [1, 2, 6, 9]] = [-6, 5, 2, 4]
        self.original = self.field.copy()
        self.files()

    def files(self, dt=.25, split=2, order=(20, 1)):
        for rank, sl in enumerate((slice(None, split), slice(split, None)), 1):
            for phase, rows in enumerate((self.old, self.new), 1):
                h = [572, phase, 12, rank, .02, -21, dt, 2]
                values = rows.copy()
                if phase == 2:
                    values[:, 0] = order
                np.r_[h, values[sl].ravel()].astype("<f8").tofile(self.root/f"well_{phase}_{rank:05d}.bin")

    def run_check(self):
        return refresh(self.root, self.field, self.mask, step=572, aexp=.02, time=-21, ranks=2)

    def reject(self):
        with self.assertRaises(ValueError):
            self.run_check()
        np.testing.assert_array_equal(self.field, self.original)

    def test_half_kick_and_unselected_cells(self):
        with patch("g451_well_native.CHUNK", 1):
            record = self.run_check()
        self.assertEqual(record["rank_cells"], [2, 0])
        self.assertEqual(record["changed_phi"], 2)
        self.assertEqual(record["changed_force"], 2)
        self.assertEqual(record["internal_energy_error_over_total"], 0.)
        self.assertEqual(record["momentum_error_over_local_scale"], 0.)
        expected = self.original.copy()
        expected[self.mask] = [2, 2, 0, 0, 3, 1, -6, 5, 2, 3, 1]
        np.testing.assert_array_equal(self.field, expected)

    def test_missing_and_truncated(self):
        for phase in (1, 2):
            with (self.root / f"well_{phase}_00001.bin").open("r+b") as stream:
                stream.truncate(64 + 80)
        self.reject()
        with (self.root / "well_1_00001.bin").open("ab") as stream:
            stream.write(b"x")
        self.reject()

    def test_ownership_and_duplicate(self):
        self.files(order=(1, 20), split=1)
        self.reject()
        self.old[:, 0] = 20
        for split in (1, 2):
            self.files(order=(20, 20), split=split)
            self.reject()

    def test_energy_and_force(self):
        for column in (2, 6, 9):
            self.new[1, column] += .01
            self.files(split=1)
            self.reject()
            self.new[1, column] -= .01

    def test_mismatched_potential(self):
        self.old[1, 1] = 0
        self.files()
        self.reject()

    def test_clock_and_index(self):
        self.files(dt=.125)
        self.reject()
        for index in (-1, 2, 1.5, 24, np.nan):
            self.old[1, 0] = index
            self.files(order=(20, index))
            self.reject()

    def test_phase_time(self):
        with (self.root/"well_2_00002.bin").open("r+b") as f:
            f.seek(5*8)
            f.write(np.array([-20.], dtype="<f8").tobytes())
        self.reject()


class Selection(unittest.TestCase):
    def test_overlapping_including_rejections(self):
        trace = np.ones((28, 31, 33), dtype=bool)
        origin = np.array([30, 40, 50])
        rows = [dict(cell_xyz=[42, 54, 63+z], status=label,
                     radii=[dict(half_width_cells=k) for k in (8, 12)])
                for z, label in enumerate(("candidate", "below_criterion", "insufficient_coverage"))]
        saved = dict(peaks=rows, counts={row["status"]: 1 for row in rows})
        mask, selected = select(saved, origin, trace)
        self.assertEqual(len(selected), 2)
        self.assertEqual(mask.sum(), 25*25*26)
        with tempfile.TemporaryDirectory() as tmp, patch("g451_well_replay.selection",
                return_value=(origin, mask, selected, saved)):
            prepare(Path(tmp), "extend", "dummy")
            raw = np.fromfile(Path(tmp)/"well_mask.bin", dtype=np.int8)
            np.testing.assert_array_equal(raw.reshape(trace.shape, order="F"), mask)
            self.assertTrue(mask[0, 2, 1])
            self.assertFalse(mask[0, 2, 27])

    def test_change_in_decision_and_baseline(self):
        meta = dict(box_kpc=4096., velocity_unit_kms=1., H_kms_kpc=.01,
                    background_inward_m_s2_kpc=0., omega_m=.31, omega_b=.05)
        xyz = np.stack(np.mgrid[-12:13, -12:13, -12:13], axis=-1)
        field = np.zeros((25, 25, 25, 11))
        field[..., 0] = field[..., 10] = 1.
        field[..., 4] = .01
        origin = np.array([1, 2, 3])
        saved = evaluate(field, origin, [dict(cell_xyz=[13, 14, 15])], meta)
        evaluate(field, origin, saved, meta, baseline=True)
        field[..., 6] = .5*np.sum(xyz**2, axis=-1)
        field[..., 7:10] = -xyz
        with self.assertRaises(ValueError):
            evaluate(field, origin, saved, meta, baseline=True)
        fresh = evaluate(field, origin, saved, meta)
        result = compare(saved, fresh)
        self.assertEqual(result["transitions"], {"below_criterion to candidate": 1})

    def test_empty_selection(self):
        saved = dict(counts={"insufficient_coverage": 1})
        mask = np.zeros((4, 5, 6), bool)
        with tempfile.TemporaryDirectory() as tmp, patch("g451_well_replay.selection",
                return_value=(np.zeros(3), mask, [], saved)):
            prepare(Path(tmp), "step621", "dummy")
            self.assertFalse((Path(tmp)/"well_grid.txt").exists())
            self.assertEqual(json.loads((Path(tmp)/"selection.json").read_text())["temporary_bytes"], 0)

    def test_cleanup_refuses_links_and_protects_other_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            protected = root / "data_00003.h5"
            protected.write_bytes(b"abc")
            write(root/"comparison.json", {})
            for stage in ("extend", "step621"):
                folder = root / stage
                folder.mkdir()
                write(folder/"selection.json", dict(cells=1, temporary_bytes=1187))
                write(folder/"measured.json", dict(meta=dict(synchronized=True),
                      audit=dict(cells=1, rank_cells=[1]+[0]*7)))
                for phase in (1, 2):
                    for rank in range(1, 9):
                        (folder/f"well_{phase}_{rank:05d}.bin").write_bytes(bytes(144 if rank==1 else 64))
            (root/"extend"/"well_mask.bin").write_bytes(bytes(3))
            path = root/"step621"/"well_mask.bin"
            path.symlink_to(protected)
            with self.assertRaises(ValueError):
                cleanup(root)
            self.assertTrue((root/"extend"/"well_mask.bin").exists())
            path.unlink()
            path.write_bytes(bytes(3))
            cleanup(root)
            self.assertEqual(protected.read_bytes(), b"abc")
            self.assertEqual(len((root/"removed.tsv").read_text().splitlines()), 35)


if __name__ == "__main__":
    unittest.main()
