"""Exercise independent snapshot, pre-refresh, and refreshed measurements."""

import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from g451_force_clock_check import measure, rings, verify
from g451_force_points import frame_directions
from g451_l13_clock import prepare_stellar


class StellarForceClockTest(unittest.TestCase):
    def test_preserve_accepted_rar_radii_and_stellar_geometry(self):
        centre = [.45, .49, .52]
        spin = [.47, .14, .66]
        group = dict(first_star_id=451, stars=7, centre_box=centre,
                     kinematics=dict(spin_axis=spin, bulk_velocity_kms=[-4., 0., 1.]))
        radii = [.25, 1., 1.4]
        sample = dict(g_grav=1.e-10, vphi_kms=20., vr_rms_peculiar_kms=1.5, native_leaves=32)
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            out = root / "output_00007"
            out.mkdir()
            data = out / "data_00007.h5"
            (root / "summary.json").write_text('{"step": 527, "aexp": 0.1, "active_stars": 9}')
            report = root / "stellar_rar.json"
            report.write_text(json.dumps(dict(aexp=.1, models=dict(l=dict(
                snapshot=str(data), status="stellar_frame", group=group, selected=group, hubble_kms_per_kpc=.7,
                rings=[dict(sample, radius_kpc=r, flags=["centre_cell"] if r == .25 else []) for r in radii])))))
            native = [dict(radius_physical_kpc=r, inward_force_median_m_s2=sample["g_grav"],
                           distinct_leaf_cells=sample["native_leaves"], azimuths_in_center_leaf=0,
                           cell_width_physical_min_median_max_kpc=[.1, .1, .15], outward_or_zero_force_azimuths=0,
                           gas=dict(mean_vphi_km_s=20., mean_vr_km_s=-1., rms_vr_km_s=1.5,
                                    variance_vphi_km2_s2=4.)) for r in radii]
            with (patch("g451_l13_clock.measure", return_value={"rings": native}) as read,
                  patch("g451_l13_clock.plan") as planner):
                result = prepare_stellar(data, report, 32)
                self.assertEqual(result["accepted_proper_kpc"], [1., 1.4])
                self.assertEqual(read.call_args.args, (data, radii, [0.], centre, spin, 64))
                frame = planner.call_args.args[1]["stellar"]
                self.assertEqual(frame["spin_axis"], spin)
                self.assertEqual(frame["xyz_box"], centre)
                self.assertEqual(frame["hubble_kms_per_kpc"], .7)
                native[1]["distinct_leaf_cells"] = 17
                with self.assertRaisesRegex(ValueError, "different AMR leaf samples"):
                    prepare_stellar(data, report, 32)

    def test_snapshot_to_refresh_delta_is_separate_from_the_gravity_kick(self):
        frame = dict(spin_axis=[0., 0., 1.], bulk_kms=[0., 0., 0.],
                     hubble_kms_per_kpc=4., index=list(range(9)))
        meta = dict(azimuths=8, force_si=1., vel_kms=1., frames={"stellar": frame})
        radial, tangent = frame_directions(frame, meta["azimuths"])
        saved = np.zeros((9, 8))
        saved[1:, :3] = -radial
        saved[:, 3] = 1.
        saved[1:, 4:7] = 2. * tangent
        saved[:, 7] = 2. + .5 * np.sum(saved[:, 4:7]**2, axis=1)
        frame["rings"] = [dict(r_kpc=1., distinct_cells=8, centre_hits=0, max_cell_kpc=.125,
                               **{k: v[0] for k, v in measure(saved, frame, meta).items()})]
        before = saved.copy()
        before[1:, 3] = 2.
        before[1:, 4:7] = 6. * tangent
        before[:, 7] = 2. + .5 * np.sum(before[:, 4:7]**2, axis=1) / before[:, 3]
        after = before.copy()
        after[1:, :3] *= 1.25
        dt = np.full(9, .125)
        after[:, 4:7] += .5 * dt[:, None] * before[:, 3, None] * (after[:, :3] - before[:, :3])
        after[:, 7] = 2. + .5 * np.sum(after[:, 4:7]**2, axis=1) / after[:, 3]

        with self.assertRaises(AssertionError):
            verify(saved, before, after, dt)
        checks = verify(saved, before, after, dt, measure_pre_refresh_changes=True)
        self.assertEqual(checks["before_sync_minus_checkpoint"]["rho"]["different"], 8)
        row, = rings(meta, before, after, checkpoint=saved)
        self.assertAlmostEqual(row["delta_g_dex"], np.log10(1.25))
        self.assertAlmostEqual(row["saved_vphi_kms"], 2.)
        self.assertAlmostEqual(row["before_refresh_vphi_kms"], 3.)
        self.assertAlmostEqual(row["delta_vphi_from_refresh_kms"], 0.)
        self.assertAlmostEqual(row["delta_vphi_kms"], 1.)
        self.assertFalse(row["saved_streaming_dominates"])
        self.assertFalse(row["refreshed_streaming_dominates"])
        after[1, 3] += 1.
        with self.assertRaises(AssertionError):
            verify(saved, before, after, dt, measure_pre_refresh_changes=True)


if __name__ == "__main__":
    unittest.main()
