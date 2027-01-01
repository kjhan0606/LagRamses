"""Regression checks against real accounting and synthetic first-status messages."""
import unittest
from unittest.mock import patch

from g451_time_outlook import EPOCHS, ROOT, WRITERS, calibration, from_status, read, read_accounting, scenario


class OutlookTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = calibration()

    def status(self):
        jobs = {m: dict(job_id=j, state="COMPLETED", exit_code="0:0", elapsed_seconds=s)
                for (m, j), s in zip(WRITERS.items(), [39294, 27250], strict=True)}
        jobs["analysis"] = dict(job_id="1915482", state="COMPLETED", exit_code="0:0")
        return dict(group=451, initial_level=13, stage="first_common_snapshot",
                    verified=True, status="verified", aexp=EPOCHS["epoch"], jobs=jobs,
                    models={m: dict(forecast={"original": m}) for m in WRITERS})

    def test_archived_wall_time(self):
        # Reapplying unit scale must recover whole-job elapsed seconds,
        # including each restart, without counting the initial epoch twice.
        result = from_status(self.status(), self.reference)
        legs = result["replay_of_l12_costs"]
        times = legs["z49"]["cumulative_model_hours"]
        self.assertAlmostEqual(times["l"]*3600, 40265 + 44709 + 42619)
        self.assertAlmostEqual(times["q"]*3600, 27869 + 54716 + 62985)
        self.assertAlmostEqual(legs["z49"]["paired_hours"]*3600, 40265 + 54716 + 62985)
        self.assertGreater(legs["z49"]["paired_hours"], max(times.values()))
        self.assertEqual(result["direct_windows"]["q"], {"original": "q"})

    def test_reference_outside_short_window(self):
        for window in ("4", "12"):
            self.assertLess(self.reference["l"]["recorded_over_direct"][window], 1.03)
            self.assertGreater(self.reference["q"]["recorded_over_direct"][window], 1.87)

    def test_clock_choice(self):
        self.assertAlmostEqual(self.reference["l"]["last_leg_clock_ratio"], 1.23853243)
        self.assertAlmostEqual(self.reference["q"]["last_leg_clock_ratio"], 1.12007001)

    def test_invalid_producers(self):
        for key, value in (("job_id", "1801899"), ("state", "RUNNING"), ("elapsed_seconds", 0)):
            record = self.status()
            record["jobs"]["q"][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                from_status(record, self.reference)

    def test_missing_or_failed_report(self):
        record = self.status()
        record["jobs"]["analysis"]["exit_code"] = "1:0"
        with self.assertRaises(ValueError):
            from_status(record, self.reference)
        record = self.status()
        record["verified"] = False
        with self.assertRaises(ValueError):
            from_status(record, self.reference)

    def test_invalid_reference(self):
        def bad(path):
            rows = read_accounting(path)
            if "1804835" in rows:
                rows["1804835"]["AllocCPUS"] = "64"
            return rows
        with patch("g451_time_outlook.read_accounting", side_effect=bad):
            with self.assertRaisesRegex(ValueError, "1804835"):
                calibration()

    def test_consistent_with_independent_segmented_replay(self):
        plan = read(ROOT / "g451_l13_first_pair_1915476_1915477/plan.json")
        stages = scenario({m: plan["models"][m]["estimated_hours"] for m in WRITERS}, self.reference)
        # The scheduling replay uses MPI times and extra startup at the split.
        # This alternative uses complete Slurm allocations for the three L12 legs.
        split = read(ROOT / "g451_z49_rehearsal_1919917/revised.json")["legs"]
        for m in WRITERS:
            simulation = sum(leg["models"][m]["replay_h"] for leg in split)
            reference = sum(stages[label]["leg_hours"][m] for label in ("z59", "z49"))
            self.assertLess(abs(simulation / reference - 1), .04)


if __name__ == "__main__":
    unittest.main()
