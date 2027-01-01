"""Test the different locations of the G451 mesh and population reports."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import unittest

from g451_live_mesh import mesh_history, summarize
from g451_l13_live_status import native_sample


def sample(model, label, level, stars, *, duplicate=0, mismatch=0, expansion=None, elapsed=None):
    # One refined oct on each level above the uniform level 8 mesh.
    cells = 8**8 + 7*(level-8)
    counts = [cells + mismatch, 10 if model == "l" else 0, 0, stars, 0, 0, 0, 0, duplicate, 0, 0, 1]
    nvar = 18 if model == "l" else 19
    a = .02 + label*.0001 if expansion is None else expansion
    inventory = (f"RAR_GLOBAL_INVENTORY_V1{'before_agn' if model == 'l' else 'after_native_birth'} "
                 f"{label if model == 'l' else label-1} {a}\n{nvar} " + "0 "*nvar +
                 "\n" + " ".join(map(str, counts)) + "\n")
    mesh = " Mesh structure\n" + "".join(
        f" Level {i:2d} has {8**(i-1) if i <= 8 else 1} grids (1,)\n" for i in range(1, level+1))
    clock = f"Total running time: {100*label if elapsed is None else elapsed}.0 s\n"
    head = (f"RAR_GLOBAL_INVENTORY_V1after_cooling {label-1} {a}\n" + clock +
            f"RAR_MERGED_AGN_INVENTORY_V1 before_agn {label}\n" + inventory
            if model == "l" else inventory + clock)
    return (head + mesh + f" Main step= {label} mcons= 0\n").encode()


def read(model, raw, cap=100000):
    with TemporaryDirectory() as tmp, patch("g451_l13_live_status.TAIL_BYTES", cap):
        path = Path(tmp)/"rank_0.log"
        path.write_bytes(raw)
        return native_sample(path, model)


class LiveMesh(unittest.TestCase):
    def test_growth_and_populations_in_both_models(self):
        for model in "lq":
            raw = b"".join(sample(model, i, level, count) for i, level, count in
                           [(1, 12, 0), (2, 13, 0), (3, 20, 2)])
            data, rows = read(model, raw)
            report = summarize(data, model, rows)
            self.assertEqual(report["first_step_at_finest_level_in_sample"], {"12":1,"13":2,"20":3})
            self.assertEqual(report["first_in_sample"], dict(stars=3, sinks=1, birth_level_leaves=3))
            self.assertEqual(report["latest"]["birth_level_leaves"], 8)
            self.assertEqual(report["latest"]["stars"], 2)
            self.assertEqual(report["latest"]["dm"], 10 if model == "l" else 0)

    def test_partial_tail_and_bounded_read(self):
        for model in "lq":
            raw = sample(model, 1, 12, 0) + sample(model, 2, 13, 0) + sample(model, 3, 20, 4)[:-3]
            data, rows = read(model, raw, len(raw)-5)
            self.assertEqual([r["step"] for r in rows], [2, 3])
            report = summarize(data, model, rows)
            self.assertEqual(report["sampled_steps"], 1)
            self.assertEqual(report["latest"]["step"], 2)
            self.assertEqual(report["latest"]["stars"], 0)

    def test_reject_inconsistent_grid_or_population(self):
        for model in "lq":
            for args in (dict(mismatch=1), dict(duplicate=1)):
                data, rows = read(model, sample(model, 1, 12, 0, **args))
                with self.assertRaises(ValueError):
                    mesh_history(data, model, rows)
            for old, new in [(b"Level 10", b"Level 11"), (b"Main step= 1", b"Main step= 2"),
                             (b"Mesh structure", b"Lost record")]:
                data, rows = read(model, sample(model, 1, 12, 0).replace(old, new))
                with self.assertRaises(ValueError):
                    mesh_history(data, model, rows)

    def test_lcdm_needs_merged_list_and_matching_epoch(self):
        data, rows = read("l", sample("l", 1, 12, 0))
        with self.assertRaisesRegex(ValueError, "merged"):
            mesh_history(data.replace(b"MERGED", b"OTHER"), "l", rows)
        with self.assertRaisesRegex(ValueError, "disagree"):
            mesh_history(data, "l", [dict(rows[0], a=.1)])
