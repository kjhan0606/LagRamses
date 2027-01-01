"""Checks use synthetic rotation curves only. No galaxy image enters the manuscript."""
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from g451_joint_rar import joint_intervals
from g451_rar_figure import make_figure, panels
from g451_sparc import match_joint
from test_g451_joint_rar import fixture
from test_g451_sparc import galaxy


def example():
    inputs = fixture()
    joint = joint_intervals(*inputs)
    frames = {k: {m: dict(stars=6, leave_one_out_spin=dict(defined_axes=6, undefined_axes=0,
                 maximum_axis_change_deg=5.)) for m in "lq"} for k in ("l12", "l13")}
    joint.update(epoch="z3", aexp=.25, lcdm_resolution=dict(meets_target=True,
                 count_bounds=[1_111_111, 1_234_567], target=1_000_000),
                 stellar_spin=dict(frames=frames, single_star_dependent_frames=[]),
                 stellar_centre_matches=inputs[0]["stellar_centre_matches"])
    return joint, match_joint(joint, galaxy()+galaxy("b", -.15)+galaxy("c", .18), {})


def archive(folder, joint, observed):
    (folder/"COMPLETE").write_text("G451_JOINT_RAR_VERIFIED measure ready\n")
    files = {"joint.json": json.dumps(joint), "sparc.json": json.dumps(observed),
             "sparc-status.txt": "covered_intervals_evaluated\n"}
    manifest = ""
    for name, text in files.items():
        (folder/name).write_text(text)
        manifest += f"{hashlib.sha256(text.encode()).hexdigest()}  {name}\n"
    (folder/"artifacts.sha256").write_text(manifest)


class FigureTest(unittest.TestCase):
    def test_absolute_accelerations_and_difference(self):
        joint, obs = example()
        state, (page,) = panels(joint, obs)
        self.assertEqual(state, "measured")
        self.assertEqual(page["galaxies"], 3)
        for row in page["tracks"].values():
            for model, boost in (("l", .2), ("q", .4)):
                np.testing.assert_allclose(page["law"] + row[model][1], page["x"]+boost)
            np.testing.assert_allclose(row["delta"], np.repeat([[.18], [.2], [.22]], 3, axis=1))
        self.assertFalse(np.array_equal(page["segments"]["l12"]["q"], page["segments"]["l13"]["q"]))

    def test_no_local_galaxy_is_not_zero_residual(self):
        joint, _ = example()
        unmatched = match_joint(joint, galaxy(offset=0., radii=(30., 31., 32.)), {})
        for data in (None, unmatched):
            _, (page,) = panels(joint, data)
            self.assertIsNone(page["obs"])
            self.assertEqual(page["galaxies"], 0)

    def test_narrow_interval_ticks(self):
        from g451_rar_figure import draw
        import matplotlib.pyplot as plt
        _, (page,) = panels(*example())
        page["x"] = np.linspace(-11.001234, -11.001233, 3)
        fig = draw(page)
        labels = [tick.get_text() for tick in fig.axes[4].get_xticklabels()]
        self.assertEqual(len(set(labels)), 3)
        self.assertTrue(any("Offset" in t.get_text() for t in fig.texts))
        plt.close(fig)

    def test_observed_grid_and_epoch(self):
        joint, obs = example()
        with self.assertRaises(ValueError):
            panels(joint, dict(obs, epoch="z1"))
        obs["intervals"][0]["reference"]["log_gbar"][1] += .001
        with self.assertRaises(AssertionError):
            panels(joint, obs)

    def test_bad_simulation_inputs(self):
        for error in ("coarse", "count", "difference", "centre"):
            joint, obs = example()
            row = joint["intervals"][0]
            if error == "coarse":
                row["outer_apertures"]["l12"]["l"]["coarse_cdm_count"] = 1
            if error == "count":
                joint["lcdm_resolution"]["count_bounds"][0] = 999_999
            if error == "difference":
                row["views"][0]["samples"][0]["q_minus_l_dex"]["l12"]["fine_median"] += .001
            if error == "centre":
                joint["stellar_centre_matches"]["q"]["status"] = "missing"
            with self.subTest(error=error), self.assertRaises((ValueError, AssertionError)):
                panels(joint, obs)

    def test_spin_or_support_missing(self):
        joint, obs = example()
        spin = joint["stellar_spin"]
        spin["frames"]["l13"]["q"]["leave_one_out_spin"].update(defined_axes=5, undefined_axes=1)
        spin["single_star_dependent_frames"] = [["l13", "q"]]
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            for candidate in (joint, dict(joint, status="no_four_way_low_acceleration_interval",
                                          projected_intervals_without_enclosed_coarse_cdm=0, intervals=[])):
                archive(folder, candidate, obs)
                output = folder/"empty.pdf"
                self.assertEqual(make_figure(folder, output)["pages"], [])
                self.assertFalse(output.exists())

    def test_reject_bad_digest_and_prevent_overwrite(self):
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            archive(folder, *example())
            output = folder/"test.pdf"
            result = make_figure(folder, output)
            self.assertEqual(len(result["pages"]), 1)
            self.assertTrue(output.read_bytes().startswith(b"%PDF"))
            with self.assertRaises(FileExistsError):
                make_figure(folder, output)
            (folder/"joint.json").write_text("{}")
            with self.assertRaises(ValueError):
                make_figure(folder, folder/"new.pdf")


if __name__ == "__main__":
    unittest.main()
