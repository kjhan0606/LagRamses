"""Test the native log and live-checkpoint contract of the G451 capture replay."""
from pathlib import Path
import sys
import unittest

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "tests"), str(ROOT / "patch/lagRamses/aux")]
from g451_q_capture_check import CAPTURE, FEEDBACK, SOURCE, capture_history, check_seed_input


# Intel list-directed output puts the two character fields together and
# wraps longer records. The event in this fixture is synthetic.
BEFORE = f""" {FEEDBACK} 4 -50.2250716189495
           2  0.996901050760988      -2.775383434065020E-006
 -2.863028134869274E-006 -3.012011040452612E-006  4.031420009914043E-007
  8.012302650066802E-009 -2.011917616439566E-013 -6.474073688604374E-013
 -2.334051386013816E-013  1.081491454972360E-014
"""
EVENT = f""" {CAPTURE} 4 -50.2250716189495 2
 1 1.0D-015
"""
AFTER = f""" {SOURCE} 4 -50.2250716189495 1
 16 8.012302650066802E-009 8.012302650066802E-009
 0.0
"""


class CaptureReplay(unittest.TestCase):
    def test_wrapped_transaction(self):
        for gap in ("", " ", "\t"):
            before = BEFORE.replace("after_feedback", gap + "after_feedback")
            result = capture_history(before + EVENT + AFTER, 1)
            np.testing.assert_array_equal(result, [[4, -50.2250716189495, 2, 1, 1.e-15]])

    def test_requires_feedback_and_publication_at_same_time(self):
        for text in (EVENT + BEFORE + AFTER, BEFORE + AFTER + EVENT,
                     BEFORE.replace("4 -50.", "3 -50.") + EVENT + AFTER,
                     BEFORE + EVENT + AFTER.replace("-50.", "-49."),
                     BEFORE + EVENT.replace("1.0D-015", "NaN") + AFTER,
                     BEFORE + EVENT.splitlines()[0] + "\n" + AFTER):
            with self.subTest(text=text), self.assertRaises(ValueError):
                capture_history(text, 1)

    def test_requires_recorded_source_kernel_and_live_stars(self):
        with h5py.File("seed.h5", "w", driver="core", backing_store=False) as f:
            h = f.create_group("header").attrs
            h.update(ncpu=4, nstep_coarse=4, nlevelmax=10, qumond_sync_schema=2,
                     qumond_previous_step=3, qumond_source_generation=4, qumond_source_mode=127,
                     qumond_force_enabled=1, qumond_birth_level=5, qumond_initial_particle_level=5,
                     qumond_cloud_schema=1, qumond_cloud_kernel=1, qumond_cloud_units=1,
                     qumond_cloud_boxlen=1., qumond_particle_cloud_width=.03125, aexp=.02012)
            p = f.create_group("particles")
            p.attrs["nstar_tot"] = 33
            p["identity"] = np.r_[1:34, np.repeat([-1, -2], 2109)]
            p["ptypep"] = np.repeat([1, 2], [33, 4218])
            f.create_group("sinks").attrs["nindsink"] = 2
            f["sinks/idsink"] = [1, 2]
            with self.assertRaisesRegex(ValueError, "sink_cloud_width"):
                check_seed_input(f)
            h["qumond_sink_cloud_width"] = .125
            with self.assertRaisesRegex(ValueError, "sink_cloud_width"):
                check_seed_input(f)
            h["qumond_sink_cloud_width"] = .03125
            np.testing.assert_array_equal(check_seed_input(f), np.arange(1, 34))
            p["identity"][0] = 2
            with self.assertRaisesRegex(ValueError, "two-tracer"):
                check_seed_input(f)


if __name__ == "__main__":
    unittest.main()
