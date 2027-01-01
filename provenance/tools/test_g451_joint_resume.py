"""Exercise the G451 restart registration using synthetic receipts and Slurm responses."""

import json
import subprocess
import unittest
from unittest.mock import patch

from g451_joint_resume import continuation_request, register_followup, register_resume
from g451_l13_history import EPOCHS
import test_g451_first_rar_observer as fixtures


PLANNER = "303|rar-g451-l13-z29-plan"


class ResumeRegistration(unittest.TestCase):
    def setUp(self):
        self.fixture = fixtures.ObserverTest()
        self.fixture.setUp()
        self.addCleanup(self.fixture.doCleanups)
        self.fixture.joint_measurement()
        self.directory = self.fixture.analysis / "g451_joint_measure_501"
        for name in ("restart.sbatch", "resolution.sbatch", "job.sbatch"):
            (self.directory / name).write_text("synthetic source")
        self.claim = self.fixture.analysis / "g451_joint_resume_registration_303"
        self.revision = "e" * 40
        self.commands = []
        self.live = PLANNER + "|PENDING\n"
        self.accounting = PLANNER + "|PENDING|0:0\n"
        self.reject_submission = False

        def run(args, **kwargs):
            self.commands.append(args)
            if args[0] == "squeue":
                return subprocess.CompletedProcess(args, 0, self.live, "")
            if args[:2] == ["sbatch", "--test-only"]:
                return subprocess.CompletedProcess(args, 0, "", "preflight")
            self.assertEqual(args[:2], ["sbatch", "--parsable"])
            if self.reject_submission:
                return subprocess.CompletedProcess(args, 1, "", "uncertain reply")
            return subprocess.CompletedProcess(args, 0, f"{700 + len(self.submissions())};grammar\n", "")

        def account(args, **kwargs):
            self.commands.append(args)
            return self.accounting

        for name, replacement in (("run", run), ("check_output", account)):
            handle = patch(f"g451_joint_resume.subprocess.{name}", side_effect=replacement)
            handle.start()
            self.addCleanup(handle.stop)

    def register(self):
        return register_resume(self.fixture.base, self.directory, self.revision, "501")

    def submissions(self):
        return [args for args in self.commands if args[:2] == ["sbatch", "--parsable"]]

    def test_one_guarded_plan_after_the_measurement_and_live_original(self):
        result = self.register()
        self.assertEqual((result["status"], result["job"], result["dependency"]), ("registered", "701", "501:303"))
        self.assertEqual((self.claim / "planner.txt").read_text(), "701\n")
        cmd, = self.submissions()
        self.assertIn("--dependency=afterok:501:303", cmd)
        self.assertIn("--kill-on-invalid-dep=yes", cmd)
        self.assertEqual(cmd[-7:], [self.revision, "plan-z29", "1914681", "103", "104", "301", "501"])
        self.assertEqual(self.register()["status"], "already_claimed")
        self.assertEqual(len(self.submissions()), 1)

    def test_completed_original_needs_no_scheduler_dependency(self):
        self.accounting = PLANNER + "|COMPLETED|0:0\n"
        self.live = ""
        self.assertEqual(self.register()["dependency"], "501")

    def test_original_already_advanced_or_failed(self):
        self.accounting = PLANNER + "|COMPLETED|0:0\n"
        marker = self.fixture.analysis / "g451_l13_z29_plan_303/COMPLETE"
        marker.write_text("G451_L13_Z29_RUNS_SUBMITTED\n")
        self.assertEqual(self.register()["status"], "original_planner_did_not_pause")
        self.accounting = PLANNER + "|FAILED|1:0\n"
        with self.assertRaisesRegex(ValueError, "no live or successful Slurm record"):
            self.register()
        self.assertEqual(self.submissions(), [])

    def test_common_support_and_ends_of_the_measured_sequence(self):
        self.fixture.joint_measurement("matched_support")
        self.assertEqual(self.register()["status"], "common_interval")
        self.assertEqual(self.commands, [])
        observed = json.loads((self.directory / "observed.json").read_text())
        for epoch, action in (("z49", "existing_z39_plan"), ("z0", "last_epoch")):
            selected = continuation_request(self.fixture.base, dict(observed, epoch=epoch),
                                            dict(epoch=epoch, aexp=EPOCHS[epoch],
                                                 status="no_four_way_low_acceleration_interval"), "501")
            self.assertEqual(selected["status"], action)

    def test_measurement_and_restart_require_the_same_spin_evidence(self):
        import copy
        from g451_l13_resume_guard import continuation_reason
        good = dict(stars=4, leave_one_out_spin=dict(defined_axes=4, undefined_axes=0,
                                                     maximum_axis_change_deg=177.))
        frames = {k: {m: copy.deepcopy(good) for m in "lq"} for k in ("l12", "l13")}
        spin = dict(frames=frames, single_star_dependent_frames=[])
        diagnostic = dict(projected_intervals_without_enclosed_coarse_cdm=1,
                          intervals=[dict(views=[{}], no_coarse_cdm_enclosed=True)], stellar_spin=spin)
        self.fixture.joint_measurement("matched_support", **diagnostic)
        self.assertEqual(self.register()["status"], "common_interval")
        self.assertEqual(self.commands, [])
        frames["l12"]["l"]["leave_one_out_spin"].update(defined_axes=3, undefined_axes=1)
        with self.assertRaisesRegex(ValueError, "spin summary"):
            continuation_reason(dict(status="matched_support", **diagnostic))
        spin["single_star_dependent_frames"] = [["l12", "l"]]
        bad = copy.deepcopy(diagnostic)
        bad["intervals"][0]["no_coarse_cdm_enclosed"] = False
        with self.assertRaisesRegex(ValueError, "clean projected interval"):
            continuation_reason(dict(status="matched_support", **bad))
        bad = copy.deepcopy(diagnostic)
        bad["stellar_spin"]["frames"]["l13"]["q"]["stars"] = 3
        with self.assertRaisesRegex(ValueError, "spin omission"):
            continuation_reason(dict(status="matched_support", **bad))
        self.fixture.joint_measurement("matched_support", **diagnostic)
        check, _ = fixtures.checked_resume(self.fixture.base, "1914681", "z29", "103", "104", "301", "501")
        result = self.register()
        self.assertEqual(result["status"], "registered")
        self.assertEqual(result["reason"], "stellar_axis_depends_on_one_star")
        self.assertEqual(result["reason"], check["reason"])
        self.assertEqual(self.register()["status"], "already_claimed")
        self.assertEqual(len(self.submissions()), 1)

    def test_uncertain_submission_is_recorded_without_repeating_it(self):
        self.reject_submission = True
        with self.assertRaises(subprocess.CalledProcessError):
            self.register()
        self.assertEqual((self.claim / "submission.txt").read_text(), "uncertain reply")
        self.assertEqual(self.register()["status"], "already_claimed")
        self.assertEqual(len(self.submissions()), 1)

    def test_followup_waits_for_the_resumed_native_pair_and_reuses_the_measured_low_plan(self):
        resumed = self.register()
        (self.directory / "resume-registration.json").write_text(json.dumps(resumed))
        self.live = "701|rar-g451-l13-z29-plan|PENDING\n"
        self.accounting = "701|rar-g451-l13-z29-plan|PENDING|0:0\n"
        follow = register_followup(self.fixture.base, self.directory, self.revision, "501")
        self.assertEqual((follow["registrar"], follow["observer"], follow["low_plan"]), ("702", "703", "201"))
        _, registrar, observer = self.submissions()
        self.assertIn("--dependency=afterok:501:701", registrar)
        self.assertEqual(registrar[-6:], ["register-first-rar", "1914681", "701", "201", "z29", "l12-z39"])
        self.assertIn("--dependency=afterok:702", observer)
        self.assertEqual(observer[-6:], ["wait", "702", "702", *fixtures.EARLY.values()])
        self.assertEqual(register_followup(self.fixture.base, self.directory, self.revision, "501")["status"],
                         "already_claimed")
        self.assertEqual(len(self.submissions()), 3)

    def test_followup_from_z49_uses_the_z39_planner_already_in_the_run(self):
        self.fixture.chain("z49")
        observed = fixtures.resolve_first(self.fixture.base)
        for name in ("observed.json", "verified.json"):
            (self.directory / name).write_text(json.dumps(observed))
        fixtures.receipt(self.fixture.analysis / "g451_l13_z49_plan_202", "G451_L13_Z49_RUNS_SUBMITTED",
                         **{"children.txt": "l 103\nq 104\n", "z39-planner.txt": "203\n"})
        (self.directory / "resume-registration.json").write_text(json.dumps(dict(status="existing_z39_plan",
                                                                               epoch="z49")))
        self.live = ""
        self.accounting = "203|rar-g451-l13-z39-plan|COMPLETED|0:0\n"
        follow = register_followup(self.fixture.base, self.directory, self.revision, "501")
        self.assertEqual((follow["high_planner"], follow["low_kind"]), ("203", "l12-z29-comparison"))
        registrar, observer = self.submissions()
        self.assertIn("--dependency=afterok:501", registrar)
        self.assertEqual(registrar[-6:], ["register-first-rar", "1914681", "203", fixtures.EARLY["z29"],
                                         "z39", "l12-z29-comparison"])
        self.assertIn("--dependency=afterok:701", observer)


if __name__ == "__main__":
    unittest.main()
