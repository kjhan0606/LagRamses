"""Exercise the first outward low-acceleration selection with scheduler receipts."""

import json
import unittest

from g451_first_rar import SCIENCE_EPOCHS, first_rar
from g451_z49_registration import digest
import test_g451_z49_registration as registration_tests


class FirstProjectedRAR(unittest.TestCase):
    def setUp(self):
        self.fixture = registration_tests.RegisterZ49()
        self.fixture.setUp()
        self.addCleanup(self.fixture.doCleanups)
        self.base = self.fixture.base
        self.analysis = self.base / "analysis"
        self.fixture.planner("l13-z71", "11", "G451_L13_Z71_RUNS_SUBMITTED",
                             **{"z49-planner.txt": "20\n"})

    def node(self, directory, marker, parents, **files):
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "COMPLETE").write_text(marker + "\n")
        (directory / "parents.sha256").write_text(parents)
        for name, contents in files.items():
            (directory / name).write_text(contents)
        self.fixture.manifest(directory, ("parents.sha256", *files))

    def scan(self):
        return self.registration()[0]

    def registration(self):
        return first_rar(self.base, "99", "10", "11", "90")

    def high(self, phase, *, projected=False, pending=False, inclinations=(), outward=()):
        index = SCIENCE_EPOCHS.index(phase)
        plan_job, pair_job, projected_job = [str(20 + 3*index + offset) for offset in range(3)]
        successor = SCIENCE_EPOCHS[index + 1] if phase != "z0" else None
        next_job = str(int(plan_job) + 3)
        prefix = f"G451_L13_{phase.upper()}"
        plan_files = {"children.txt": f"l {300+2*index}\nq {301+2*index}\n",
                      f"{phase}-analysis.txt": pair_job + "\n"}
        if phase == "z49":
            plan_files["z39-planner.txt"] = next_job + "\n"
        plan = self.analysis / f"g451_l13_{phase}_plan_{plan_job}"
        self.node(plan, prefix + "_RUNS_SUBMITTED", self.fixture.stage_record, **plan_files)
        if pending and not projected:
            return
        plan_manifest = plan / "artifacts.sha256"
        pair = self.analysis / f"g451_l13_{phase}_pair_{pair_job}"
        pair_files = {}
        if successor and phase != "z49":
            pair_files[f"{successor}-planner.txt"] = next_job + "\n"
        if projected:
            pair_files["projected-job.txt"] = projected_job + "\n"
        decision = ("compare_stellar_frame_curves" if projected else
                    "continue_hydro" if successor else "present_epoch_without_comparable_rotation")
        pair_files["rotation_review.json"] = json.dumps(dict(stage=f"l13-{phase}", decision=decision))
        self.node(pair, prefix + "_PAIR_VERIFIED",
                  self.fixture.stage_record + f"{digest(plan_manifest)}  {plan_manifest}\n", **pair_files)
        if projected and not pending:
            manifest = pair / "artifacts.sha256"
            out = self.analysis / f"g451_l13_{phase}_projected_{projected_job}"
            intervals = []
            if outward:
                intervals.append(dict(gbar_bounds_m_s2=[8.e-11, 1.2e-10], inclinations_deg=list(outward)))
            result = dict(stage=f"l13-{phase}", status="evaluated",
                          common_projected_inclinations_deg=list(inclinations),
                          outward_low_acceleration=dict(reference_gbar_m_s2=1.2e-10, intervals=intervals,
                                                        common_projected_inclinations_deg=list(outward)))
            self.node(out, prefix + "_PROJECTED_VERIFIED", f"{digest(manifest)}  {manifest}\n",
                      **{"equal_acceleration.json": json.dumps(result)})

    def test_follows_the_projected_result_and_skips_a_pair_without_a_common_view(self):
        self.high("z49", projected=True, pending=True)
        action, _, candidate = self.registration()
        self.assertEqual(action, ["follow", "22"])
        self.assertIsNone(candidate)
        self.high("z49", projected=True)
        self.high("z39", projected=True, inclinations=(60,), outward=(60,))
        action, receipts, candidate = self.registration()
        self.assertEqual(action, ["already-registered", "z39", "25"])
        self.assertEqual(candidate, dict(epoch="z39", pair_job="24", lcdm_writer="302", projected_job="25"))
        self.assertIn(self.analysis / "g451_l13_z39_projected_25" / "artifacts.sha256", receipts)

    def test_z49_control_is_registered_even_when_z39_has_already_started(self):
        self.high("z49", projected=True, inclinations=(45, 60), outward=(60,))
        self.high("z39", pending=True)
        action, _, candidate = self.registration()
        self.assertEqual(action, ["already-registered", "z49", "22"])
        self.assertEqual(candidate, dict(epoch="z49", pair_job="21", lcdm_writer="300", projected_job="22"))

    def test_high_acceleration_only_follows_the_existing_z39_plan_without_a_clock(self):
        self.high("z49", projected=True, inclinations=(60,))
        action, _, candidate = self.registration()
        self.assertEqual(action, ["follow", "23"])
        self.assertIsNone(candidate)

    def test_rejects_low_acceleration_without_a_common_inclination(self):
        self.high("z49", projected=True, inclinations=(60,), outward=(75,))
        with self.assertRaisesRegex(ValueError, "Inconsistent low-acceleration"):
            self.scan()

    def test_first_late_comparison_consumes_the_verified_z29_restart(self):
        for phase in ("z49", "z39", "z29", "z24"):
            self.high(phase, projected=True, inclinations=(60,))
        self.high("z19", projected=True, inclinations=(60, 75), outward=(60,))
        action, _, candidate = self.registration()
        self.assertEqual(action, ["follow", "90"])
        self.assertEqual(candidate, dict(epoch="z19", pair_job="33", lcdm_writer="308", projected_job="34"))
        self.node(self.analysis / "g451_ic_resolution_register-z29_90",
                  "G451_IC_RESOLUTION_Z29_FOLLOWS_RESTART", self.fixture.stage_record,
                  **{"analysis_job.txt": "91\n"})
        self.assertEqual(self.scan(), ["follow", "91"])
        self.fixture.planner("l12-z29", "81", "G451_L12_Z29_RUNS_SUBMITTED",
                             **{"children.txt": "l 401\nq 402\n"})
        self.node(self.analysis / "g451_ic_resolution_register-z29_91",
                  "G451_IC_RESOLUTION_Z29_SUBMITTED", self.fixture.stage_record,
                  **{"analysis_job.txt": "92\n", "z49-registration.json": json.dumps(dict(
                      l12=dict(kind="l12-z29", state="ready", job="81", writers=["401", "402"])))})
        action, _, selected = self.registration()
        self.assertEqual(action, ["register", "z19", "81", "32", "34"])
        self.assertEqual(selected, candidate)

    def after_z49(self):
        return first_rar(self.base, "99", "10", "23", "90", "z39", "l12-z29-comparison")[0]

    def test_after_z49_reuses_both_scheduled_comparisons(self):
        self.high("z39", projected=True, inclinations=(60,), outward=(60,))
        self.assertEqual(self.after_z49(), ["already-registered", "z39", "25"])
        self.high("z39", projected=True, inclinations=(60,))
        self.high("z29", projected=True, inclinations=(60,), outward=(60,))
        self.assertEqual(self.after_z49(), ["already-registered", "z29", "28"])

    def test_after_z49_late_candidate_waits_for_the_existing_z29_writers(self):
        self.high("z39")
        self.high("z29")
        self.high("z24", projected=True, inclinations=(60,), outward=(60,))
        self.assertEqual(self.after_z49(), ["follow", "90"])
        self.fixture.planner("l12-z29", "81", "G451_L12_Z29_RUNS_SUBMITTED",
                             **{"children.txt": "l 401\nq 402\n"})
        self.node(self.analysis / "g451_ic_resolution_register-z29_90",
                  "G451_IC_RESOLUTION_Z29_SUBMITTED", self.fixture.stage_record,
                  **{"analysis_job.txt": "92\n", "z49-registration.json": json.dumps(dict(
                      l12=dict(kind="l12-z29", state="ready", job="81", writers=["401", "402"])))})
        self.assertEqual(self.after_z49(), ["register", "z24", "81", "29", "31"])

    def test_after_z49_rejects_a_z39_only_registration(self):
        with self.assertRaisesRegex(ValueError, "pre-registered z29"):
            first_rar(self.base, "99", "10", "23", "80", "z39", "l12-z39-comparison")

    def test_resumed_search_uses_the_measured_z39_control_at_the_next_eligible_epoch(self):
        self.high("z29")
        self.high("z24", projected=True, inclinations=(60,), outward=(60,))
        self.fixture.planner("l12-z39", "81", "G451_L12_Z39_RUNS_SUBMITTED",
                             **{"children.txt": "l 401\nq 402\n"})
        action, receipts, candidate = first_rar(self.base, "99", "10", "26", "81", "z29", "l12-z39")
        self.assertEqual(action, ["register-from-l12", "z24", "l12-z39", "81", "29", "31"])
        self.assertEqual(candidate["epoch"], "z24")
        self.assertIn(self.analysis / "g451_l12_z39_plan_81/artifacts.sha256", receipts)
        self.assertFalse(any("g451_l13_z49" in str(receipt) for receipt in receipts))

    def test_resumed_z29_candidate_registers_against_the_new_l13_plan(self):
        self.high("z29", projected=True, inclinations=(60,), outward=(60,))
        self.fixture.planner("l12-z39", "81", "G451_L12_Z39_RUNS_SUBMITTED",
                             **{"children.txt": "l 401\nq 402\n"})
        action, _, _ = first_rar(self.base, "99", "10", "26", "81", "z29", "l12-z39")
        self.assertEqual(action, ["register-from-l12", "z29", "l12-z39", "81", "26", "28"])

    def test_selection_at_the_present_epoch_does_not_need_a_successor(self):
        for phase in SCIENCE_EPOCHS:
            self.high(phase)
        self.assertEqual(self.scan(), ["no-comparable-epoch"])
        self.high("z0", projected=True, inclinations=(60,))
        action, _, candidate = self.registration()
        self.assertEqual(action, ["no-comparable-epoch"])
        self.assertIsNone(candidate)
        self.high("z0", projected=True, inclinations=(60,), outward=(60,))
        action, _, candidate = self.registration()
        self.assertEqual(action, ["follow", "90"])
        self.assertEqual(candidate["epoch"], "z0")

    def test_rejects_a_projected_result_from_another_pair(self):
        self.high("z49", projected=True, inclinations=(60,))
        projected = self.analysis / "g451_l13_z49_projected_22"
        (projected / "parents.sha256").write_text("other pair\n")
        self.fixture.manifest(projected, ("parents.sha256", "equal_acceleration.json"))
        with self.assertRaisesRegex(ValueError, "Different G451 source record"):
            self.scan()


if __name__ == "__main__":
    unittest.main()
