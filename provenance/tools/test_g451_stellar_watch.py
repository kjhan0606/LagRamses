"""Bound the original G451 stellar analysis to the production output sequence."""
from pathlib import Path
import tempfile
import unittest

from g451_stellar_watch import EPOCHS, LATE_SUCCESSORS, PIN, START, audit, successor, verdict


def dispatch(stage):
    owner, a, b = START.get(stage, ("45", "41", "42"))
    parents = dict(l=a, q=b)
    nxt = LATE_SUCCESSORS[stage]
    plan = dict(source_z=int(stage[1:]), analysis_execution="paired_epoch_chain",
                mode="--same-"+stage, parents=parents, paired_analysis=owner,
                models={m: dict(policy=dict(scheduled_aout=EPOCHS[nxt], input_number=6)) for m in "lq"})
    jobs = dict(l="51", q="52", pair="53")
    args = ["--dependency=afterok:"+owner+":51:52", "tools/g451_epoch_chain.sbatch",
            PIN, nxt, owner, PIN, "51", "52"]
    if stage != "z39":
        args += [a, b, "00006"]
    rows = [dict(role=k, id=v) for k, v in jobs.items()]
    rows[-1]["argv"] = args
    return stage, owner, parents, plan, jobs, rows


class WatchTests(unittest.TestCase):
    def test_all_successors(self):
        for stage, target in LATE_SUCCESSORS.items():
            self.assertEqual(successor(*dispatch(stage)), dict(stage=target, l="51", q="52", pair="53"))

    def test_bad_source_and_dependency(self):
        for stage in LATE_SUCCESSORS:
            for index in (0, 2, 4, 6):
                args = dispatch(stage)
                args[-1][-1]["argv"][index] = "--dependency=afterok:45:52" if not index else "wrong"
                with self.assertRaises(ValueError):
                    successor(*args)

    def test_reused_q_checkpoint(self):
        args = dispatch("z39")
        checksum = "a"*64
        args[3]["qumond_advance"] = dict(job="52", state="COMPLETED", reused=True,
                                         checkpoint_manifest_sha256=checksum)
        args[-1][1].update(status="reused", checkpoint_manifest_sha256=checksum)
        args[-1][-1]["argv"][0] = "--dependency=afterok:1923299:51"
        self.assertEqual(successor(*args)["stage"], "z29")
        args[-1][1]["checkpoint_manifest_sha256"] = "b"*64
        with self.assertRaises(ValueError):
            successor(*args)

    def test_wrong_start(self):
        with tempfile.TemporaryDirectory() as path, self.assertRaisesRegex(ValueError, "first pair"):
            audit(Path(path), "b"*40, "z39", "1923299", "1804895", "1910324", "0")

    def test_starless(self):
        a = dict(stage="z39", triggered=False, census={m: dict(active_stars=0) for m in "lq"})
        self.assertEqual(verdict(a)["status"], "no_stars")
        a["triggered"] = True
        with self.assertRaises(ValueError):
            verdict(a)


class Stars(unittest.TestCase):
    def setUp(self):
        radii = [.25, .5, 1., 2., 4., 8., 12., 16., 20.87]
        self.a = dict(stage="z4", triggered=True, census={m: dict(active_stars=3) for m in "lq"},
                      snapshots=["l", "q"])
        self.p = dict(stage="z4", aexp=.2, models={}, proper_radii_kpc=radii,
                      common_streaming_rings=[dict(radius_kpc=r) for r in radii[-2:]],
                      native_streaming_radii_kpc={m: radii[-2:] for m in "lq"}, stellar_frame_gas_rotation={})
        self.res = dict(stage="z4", z=4, verified_rar_report=True, models={})
        low = dict(reference_gbar_m_s2=1.2e-10, native_intervals=[], intervals=[],
                   common_projected_inclinations_deg=[])
        self.sky = dict(stage="z4", aexp=.2, stars=dict(l=3, q=3), projection_status="failed",
                        equal_acceleration=dict(status="projection_failed",
                            intrinsic_only=dict(stage="z4", outward_low_acceleration=low)),
                        outward_low_acceleration_coverage=dict(reference_gbar_m_s2=1.2e-10,
                            native=dict(bounds_m_s2=[]), projected=None))
        for m in "lq":
            selected = dict(first_star_id=1, stars=3, centre_box=[.1, .2, .3], stellar_mass_msun=30.)
            spin = dict(defined_axes=3, undefined_axes=0, maximum_axis_change_deg=5.)
            self.p["models"][m] = dict(
                snapshot=m, stars=3, selected=selected, group=dict(selected, kinematics=dict(leave_one_out_spin=spin)),
                rings=[dict(radius_kpc=r, vphi_kms=20., flags=[] if r >= 16. else ["resolution"]) for r in radii],
                particle_profile=dict(apertures=[dict(radius_kpc=r, coarse_cdm_count=0) for r in radii]))
            self.res["models"][m] = dict(aexp=.2, stellar_association=selected)
        self.res["models"]["l"]["overdensity_at_stellar_centre"] = dict(
            centre_box=selected["centre_box"], finest_cdm_target=1000000, fine_cdm_count_bounds=[1000000, 1010000],
            status="radius_bracketed")

    def result(self):
        return verdict(self.a, self.p, self.sky, self.res)

    def test_outer_candidate_and_resolution(self):
        self.assertEqual(self.result()["status"], "candidate")
        self.assertEqual(self.result()["candidate_intervals_proper_kpc"], [[16., 20.87]])
        self.res["models"]["l"]["overdensity_at_stellar_centre"]["fine_cdm_count_bounds"][0] -= 1
        self.assertEqual(self.result()["status"], "insufficient_resolution_or_spin")

    def test_one_star_controls_axis(self):
        self.p["models"]["q"]["group"]["kinematics"]["leave_one_out_spin"].update(
            defined_axes=2, undefined_axes=1)
        self.assertEqual(self.result()["single_star_dependent_models"], ["q"])
        self.assertNotEqual(self.result()["status"], "candidate")

    def test_coarse_particle_blocks_the_only_interval(self):
        row = self.p["models"]["l"]
        row["particle_profile"]["apertures"][-1]["coarse_cdm_count"] = 1
        with self.assertRaisesRegex(ValueError, "contamination"):
            self.result()
        row["rings"][-1]["flags"].append("enclosed_coarse_cdm")
        with self.assertRaisesRegex(ValueError, "masked"):
            self.result()
        self.p["native_streaming_radii_kpc"]["l"] = [16.]
        self.p["common_streaming_rings"].pop()
        self.assertEqual(self.result()["status"], "no_common_rotation_interval")
