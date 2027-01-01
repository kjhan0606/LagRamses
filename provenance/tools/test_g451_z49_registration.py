"""Check the scheduler handoffs needed for the G451 four-snapshot comparison."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from g451_z49_registration import PLANNERS, digest, registration


class RegisterZ49(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        staged = self.base / "initial_conditions/g451_reader_inputs_10"
        staged.mkdir(parents=True)
        (staged / "COMPLETE").write_text("G451_PAIRED_READER_INPUTS_VERIFIED\n")
        self.manifest(staged, ("COMPLETE",))
        manifest = staged / "artifacts.sha256"
        self.stage_record = f"{digest(manifest)}  {manifest}\n"

    def manifest(self, path, names):
        (path / "artifacts.sha256").write_text("".join(f"{digest(path / n)}  {n}\n" for n in names))

    def planner(self, kind, job, marker, **products):
        p = self.base / "analysis" / f"{PLANNERS[kind]}_{job}"
        p.mkdir(parents=True)
        (p / "COMPLETE").write_text(marker + "\n")
        (p / "parents.sha256").write_text(self.stage_record)
        for name, contents in products.items():
            (p / name).write_text(contents)
        self.manifest(p, ("parents.sha256", *products))
        return p

    def root_receipts(self):
        self.planner("l12-registration", "11", "G451_L12_Z49_PLANNER_SUBMITTED", **{"planner.txt": "21\n"})
        self.planner("l13-z71", "12", "G451_L13_Z71-PART_RUNS_SUBMITTED", **{"z71-planner.txt": "22\n"})

    def register(self, low="l12-registration", ljob="11", high="l13-z71", hjob="12"):
        return registration(self.base, "99", "10", low, ljob, high, hjob)

    def final(self, level, job, model_l, model_q):
        return self.planner(f"l{level}-z49", job, f"G451_L{level}_Z49_RUNS_SUBMITTED",
                            **{"children.txt": f"l {model_l}\nq {model_q}\n"})

    def test_follows_both_pending_planners_then_preserves_the_ready_side(self):
        self.root_receipts()
        action, _, _ = self.register()
        self.assertEqual(action, ["follow", "l12-z49", "21", "l13-z71", "22", "21", "22"])
        self.final(12, "21", "101", "102")
        self.planner("l13-z71", "22", "G451_L13_Z71_RUNS_SUBMITTED", **{"z49-planner.txt": "23\n"})
        action, _, _ = self.register("l12-z49", "21", "l13-z71", "22")
        self.assertEqual(action, ["follow", "l12-z49", "21", "l13-z49", "23", "23"])
        self.final(13, "23", "103", "104")
        action, _, _ = self.register("l12-z49", "21", "l13-z49", "23")
        self.assertEqual(action, ["compare", "101", "102", "103", "104"])

    def test_follows_completed_partial_and_intermediate_receipts_in_one_job(self):
        self.root_receipts()
        self.planner("l12-z49", "21", "G451_L12_Z49-PART_RUNS_SUBMITTED", **{"z49-planner.txt": "31\n"})
        self.final(12, "31", "101", "102")
        self.planner("l13-z71", "22", "G451_L13_Z71_RUNS_SUBMITTED", **{"z49-planner.txt": "23\n"})
        self.planner("l13-z49", "23", "G451_L13_Z49_INTERMEDIATE_PLANNER_SUBMITTED", **{"z59-planner.txt": "24\n"})
        self.planner("l13-z59", "24", "G451_L13_Z59_RUNS_SUBMITTED", **{"z49-planner.txt": "25\n"})
        self.planner("l13-z49", "25", "G451_L13_Z49-PART_RUNS_SUBMITTED", **{"z49-planner.txt": "26\n"})
        high = self.final(13, "26", "103", "104")
        action, _, receipts = self.register()
        self.assertEqual(action, ["compare", "101", "102", "103", "104"])
        self.assertEqual(len(receipts), 20)
        self.assertIn(high / "artifacts.sha256", receipts)

    def test_l12_only_advances_from_the_verified_redshift_49_writers(self):
        self.root_receipts()
        action, branches, _ = registration(self.base, "99", "10", "l12-registration", "11")
        self.assertEqual(action, ["follow", "l12-z49", "21", "21"])
        self.assertEqual(len(branches), 1)
        self.final(12, "21", "101", "102")
        action, branches, _ = registration(self.base, "99", "10", "l12-z49", "21")
        self.assertEqual(action, ["advance", "21", "101", "102"])
        self.assertEqual(branches[0].writers, ("101", "102"))

    def test_late_comparison_follows_the_l12_registration_and_l13_midpoint(self):
        self.planner("l12-z39-registration", "31", "G451_L12_Z39_FOLLOWS_Z49_PLANNER",
                     **{"analysis_job.txt": "32\n"})
        self.planner("l12-z39-registration", "32", "G451_L12_Z39_PLANNER_SUBMITTED",
                     **{"analysis_job.txt": "41\n"})
        self.planner("l13-z49", "51", "G451_L13_Z49_RUNS_SUBMITTED", **{"z39-planner.txt": "52\n"})
        action, _, _ = registration(self.base, "99", "10", "l12-z39-registration", "31",
                                    "l13-z49", "51", target="z39")
        self.assertEqual(action, ["follow", "l12-z39", "41", "l13-z39", "52", "41", "52"])

        self.planner("l12-z39", "41", "G451_L12_Z39-PART_RUNS_SUBMITTED", **{"z39-planner.txt": "42\n"})
        self.planner("l12-z39", "42", "G451_L12_Z39_RUNS_SUBMITTED", **{"children.txt": "l 101\nq 102\n"})
        self.planner("l13-z39", "52", "G451_L13_Z39_INTERMEDIATE_PLANNER_SUBMITTED",
                     **{"z39-mid-planner.txt": "53\n"})
        self.planner("l13-z39-mid", "53", "G451_L13_Z39-MID_RUNS_SUBMITTED", **{"z39-planner.txt": "54\n"})
        self.planner("l13-z39", "54", "G451_L13_Z39_RUNS_SUBMITTED", **{"children.txt": "l 103\nq 104\n"})
        action, _, _ = registration(self.base, "99", "10", "l12-z39", "41", "l13-z39", "52", target="z39")
        self.assertEqual(action, ["compare", "101", "102", "103", "104"])

    def test_z29_resolution_waits_for_the_l13_run_and_both_l12_writers(self):
        self.planner("l12-z39", "41", "G451_L12_Z39_RUNS_SUBMITTED",
                     **{"children.txt": "l 101\nq 102\n"})
        self.planner("l13-z39", "51", "G451_L13_Z39_RUNS_SUBMITTED",
                     **{"z39-analysis.txt": "52\n"})
        action, _, _ = registration(self.base, "99", "10", "l12-z39", "41",
                                    "l13-z39", "51", target="z29")
        self.assertEqual(action, ["follow", "l12-z39", "41", "l13-z39-pair", "52", "52"])
        self.planner("l13-z39-pair", "52", "G451_L13_Z39_PAIR_VERIFIED",
                     **{"z29-planner.txt": "53\n"})
        self.planner("l13-z29", "53", "G451_L13_Z29_INTERMEDIATE_PLANNER_SUBMITTED",
                     **{"z29-mid-planner.txt": "54\n"})
        self.planner("l13-z29-mid", "54", "G451_L13_Z29-MID_RUNS_SUBMITTED",
                     **{"z29-planner.txt": "55\n"})
        self.planner("l13-z29", "55", "G451_L13_Z29_RUNS_SUBMITTED",
                     **{"children.txt": "l 103\nq 104\n"})
        action, _, _ = registration(self.base, "99", "10", "l12-z39", "41",
                                    "l13-z39-pair", "52", target="z29")
        self.assertEqual(action, ["advance-resolution", "41", "101", "102", "55"])

        self.planner("l12-z29", "61", "G451_L12_Z29-PART_RUNS_SUBMITTED",
                     **{"z29-planner.txt": "62\n"})
        action, _, _ = registration(self.base, "99", "10", "l12-z29", "61",
                                    "l13-z29", "55", target="z29")
        self.assertEqual(action, ["follow", "l12-z29", "62", "l13-z29", "55", "62"])
        self.planner("l12-z29", "62", "G451_L12_Z29_RUNS_SUBMITTED",
                     **{"children.txt": "l 105\nq 106\n"})
        action, _, _ = registration(self.base, "99", "10", "l12-z29", "61",
                                    "l13-z29", "55", target="z29")
        self.assertEqual(action, ["compare", "105", "106", "103", "104"])

    def test_z29_does_not_launch_if_the_high_resolution_pair_ends_at_z39(self):
        self.planner("l12-z39", "41", "G451_L12_Z39_RUNS_SUBMITTED",
                     **{"children.txt": "l 101\nq 102\n"})
        self.planner("l13-z29", "51", "G451_L13_STELLAR_RAR_READY z39",
                     **{"acceleration_coverage.txt": "outward_low_acceleration\n"})
        action, _, _ = registration(self.base, "99", "10", "l12-z39", "41",
                                    "l13-z29", "51", target="z29")
        self.assertEqual(action, ["earlier-science-epoch"])

    def test_selected_late_epoch_uses_z29_and_compares_only_the_selected_writers(self):
        self.planner("l12-z29", "41", "G451_L12_Z29_RUNS_SUBMITTED",
                     **{"children.txt": "l 101\nq 102\n"})
        self.planner("l13-z7", "51", "G451_L13_Z7_RUNS_SUBMITTED",
                     **{"children.txt": "l 103\nq 104\n"})
        action, _, _ = registration(self.base, "99", "10", "l12-z29", "41",
                                    "l13-z7", "51", target="z7")
        self.assertEqual(action, ["advance-resolution", "41", "101", "102", "51"])

        self.planner("l12-z7", "61", "G451_L12_Z7-PART_RUNS_SUBMITTED", **{"z7-planner.txt": "62\n"})
        action, _, _ = registration(self.base, "99", "10", "l12-z7", "61",
                                    "l13-z7", "51", target="z7")
        self.assertEqual(action, ["follow", "l12-z7", "62", "l13-z7", "51", "62"])
        self.planner("l12-z7", "62", "G451_L12_Z7_RUNS_SUBMITTED", **{"children.txt": "l 105\nq 106\n"})
        action, _, _ = registration(self.base, "99", "10", "l12-z7", "61",
                                    "l13-z7", "51", target="z7")
        self.assertEqual(action, ["compare", "105", "106", "103", "104"])

    def test_late_comparison_reuses_verified_earlier_llf_writers(self):
        for origin, low, target, high in (("z39", "71", "z24", "81"), ("z24", "72", "z19", "82")):
            self.planner(f"l12-{origin}", low, f"G451_L12_{origin.upper()}_RUNS_SUBMITTED",
                         **{"children.txt": "l 111\nq 112\n"})
            self.planner(f"l13-{target}", high, f"G451_L13_{target.upper()}_RUNS_SUBMITTED",
                         **{"children.txt": "l 113\nq 114\n"})
            action, branches, _ = registration(self.base, "99", "10", f"l12-{origin}", low,
                                               f"l13-{target}", high, target=target)
            self.assertEqual(action, ["advance-resolution", low, "111", "112", high])
            self.assertEqual(branches[0].kind, f"l12-{origin}")
        for invalid in ("z49", "z14"):
            with self.assertRaisesRegex(ValueError, "Invalid L12 restart source"):
                registration(self.base, "99", "10", f"l12-{invalid}", "71", "l13-z19", "82", target="z19")

    def test_resource_review_records_both_branches_without_a_submission(self):
        self.root_receipts()
        self.planner("l12-z49", "21", "G451_L12_Z49_RESOURCE_REVIEW", **{"plan.json": "{}\n"})
        action, branches, _ = self.register()
        self.assertEqual(action, ["resource-review"])
        self.assertEqual([b.state for b in branches], ["resource_review", "waiting"])

    def test_rejects_a_receipt_from_a_different_stage(self):
        p = self.final(12, "21", "101", "102")
        (p / "parents.sha256").write_text("different initial conditions\n")
        self.manifest(p, ("parents.sha256", "children.txt"))
        with self.assertRaisesRegex(ValueError, "Different initial-condition stage"):
            self.register("l12-z49", "21")

    def test_rejects_a_loop_or_unmanifested_successor(self):
        p = self.planner("l12-z49", "21", "G451_L12_Z49-PART_RUNS_SUBMITTED", **{"z49-planner.txt": "21\n"})
        with self.assertRaisesRegex(ValueError, "Invalid or repeated G451 successor"):
            self.register("l12-z49", "21")
        self.manifest(p, ("parents.sha256",))
        with self.assertRaisesRegex(ValueError, "Missing verified z49 continuation"):
            self.register("l12-z49", "21")

    def test_rejects_shared_writer_ids(self):
        self.final(12, "21", "101", "102")
        self.final(13, "23", "103", "102")
        with self.assertRaisesRegex(ValueError, "repeated writer jobs"):
            self.register("l12-z49", "21", "l13-z49", "23")


if __name__ == "__main__":
    unittest.main()
