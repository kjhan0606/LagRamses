"""Synthetic GRAFIC tests for comparing the same volume at two initial levels."""
import json
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from zoom_trace_ic import measure


class MatchedTrace(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        # Two adjacent parents. Translation crosses the periodic boundary.
        np.savetxt(self.root/"points.txt", (np.array([[255, 5, 6], [0, 5, 6]])+.5)/256)
        (self.root/"regions.json").write_text('{"g451":{"shift":[1,1,1]}}')
        for key, omega, factor in (("l", .315, 1), ("q", .0493017, -2)):
            metadata = [{"level": 9}, {"level": 10, "fully_refined_trace_cells": 2}]
            (self.root/f"{key}.json").write_text(json.dumps(metadata))
            for level, w in ((9, 2), (10, 4)):
                path = self.root/key/f"ics/level_{level:03d}"
                path.mkdir(parents=True)
                dx = 25/.6736/(2**level)
                header = struct.pack("<i3i9fi", 48, 2*w, w, w, dx, 0, 6*w*dx,
                                     7*w*dx, .01, omega, 1-omega, 67.36, .0493017, 48)
                tag = struct.pack("<i", 8*w*w)
                ix = np.indices((w, w, 2*w))[-1]
                for n, name in enumerate(("refmap", "deltab", "velbx", "velby", "velbz")):
                    data = np.ones_like(ix) if n == 0 else 5+n*factor*ix
                    with (path/f"ic_{name}").open("wb") as stream:
                        stream.write(header)
                        for plane in data:
                            stream.write(tag + plane.astype("<f4").tobytes() + tag)

    def test_registered_anticorrelation(self):
        result = measure(self.root, "g451", "models", levels=(9, 10))
        for level, width in ((9, 2), (10, 4)):
            row = result[f"level_{level}"]
            self.assertEqual(row["cells"], 2*width**3)
            for name, norm in (("density_contrast", 1), ("peculiar_velocity_kms", np.sqrt(29))):
                for centering, n in (("about_trace_mean", 2*width), ("about_parent_cell_means", width)):
                    stats = row[name][centering]
                    self.assertAlmostEqual(stats["correlation"], -1)
                    self.assertAlmostEqual(stats["rms_left"], norm*np.std(np.arange(n)))
                    self.assertAlmostEqual(stats["right_over_left"], 2)

    def test_mask_hole(self):
        with (self.root/"q/ics/level_009/ic_refmap").open("r+b") as f:
            f.seek(60)
            f.write(struct.pack("<f", 0.))
        with self.assertRaisesRegex(ValueError, "Incomplete refinement"):
            measure(self.root, "g451", "models", levels=(9, 10))

    def test_invalid_levels(self):
        for levels in ((), (7, 10), (10, 9), (10, 10)):
            with self.assertRaises(ValueError):
                measure(self.root, "g451", "models", levels=levels)


if __name__ == "__main__":
    unittest.main()
