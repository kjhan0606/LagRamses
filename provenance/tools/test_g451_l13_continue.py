"""Check L13 wall-time accounting and reuse of the early LCDM output."""
from contextlib import chdir
import json
import math
from pathlib import Path
import shlex
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from g451_l13_continue import estimate, first_step_timing, reusable_lcdm, submit


class L13Continue(unittest.TestCase):
    def test_the_slow_initial_remap_is_charged_once(self):
        with TemporaryDirectory() as folder:
            log = Path(folder) / "rank_0.log"
            log.write_text(" Time elapsed since startup:  840.3  \n"
                           " Time elapsed since last coarse step:  80.20 s  37 mus/pt\n")
            current = first_step_timing(log, 930)
            self.assertAlmostEqual(current["one_time_s"], 849.8)
            with self.assertRaises(ValueError):
                first_step_timing(log, 800)
        reference = dict(elapsed_s=420, coarse_step_s=100)
        predicted = estimate(.01001, .01001, reference, current, .0117, 165, 39_000)
        expected_seconds = 39_000 * 80.2 / 100 + 849.8
        self.assertEqual(predicted["estimated_steps"], 165)
        self.assertAlmostEqual(predicted["estimated_hours"], expected_seconds / 3600)
        self.assertEqual(predicted["requested_hours"], math.ceil(1.5 * expected_seconds / 3600))

    def test_the_pair_reuses_the_matching_lcdm_slurm_job(self):
        with TemporaryDirectory() as folder, chdir(folder):
            base = Path(folder)
            launch = base / "analysis/g451_l13_continue_499"
            launch.mkdir(parents=True)
            (launch / "COMPLETE").write_text("G451_L13_LCDM_EPOCH_SUBMITTED\n")
            revision = "a" * 40
            plan = dict(model="l", aout=.0117, requested_ranks=32, requested_rank_gib=25, requested_hours=28)
            (launch / "plan.json").write_text(json.dumps(dict(models={"l": plan})))
            command = ["sbatch", "--parsable", str(launch / "g451_first_step.sbatch"),
                       revision, "l", "g451", "100", "l13_epoch", "300", "0"]
            row = dict(job="501", model="l", command=command)
            (launch / "children.jsonl").write_text(json.dumps(row) + "\n")
            with (patch("g451_l13_continue.BASE", base),
                  patch("g451_l13_continue.subprocess.check_output") as sacct):
                sacct.return_value = f"501|RUNNING|0:0|{shlex.join(command)}\n"
                self.assertEqual(reusable_lcdm(revision, "100", "300", "499", plan), row)
                sacct.return_value = f"501|TIMEOUT|0:0|{shlex.join(command)}\n"
                with self.assertRaisesRegex(ValueError, "needs inspection"):
                    reusable_lcdm(revision, "100", "300", "499", plan)

            script = base / "g451_first_step.sbatch"
            script.write_text("#!/bin/bash\n")
            q = dict(model="q", aout=.0117, requested_ranks=64, requested_rank_gib=24, requested_hours=24)
            with (patch("g451_l13_continue.BASE", base),
                  patch("g451_l13_continue.subprocess.check_output",
                        side_effect=("501\n", "502\n", script.read_bytes())) as slurm,
                  patch("g451_l13_continue.subprocess.run") as preflight):
                jobs = submit(revision, "500", "100", {"l": "300", "q": "301"},
                              {"l": plan, "q": q}, reused=row)
            self.assertEqual(jobs, {"l": "501", "q": "502"})
            preflight.assert_called_once()
            self.assertIn("--job-name=rar-g451-l13-epoch-q", slurm.call_args_list[1].args[0])
            self.assertIn("--mem-per-cpu=24G", slurm.call_args_list[1].args[0])
            children = [json.loads(line) for line in Path("children.jsonl").read_text().splitlines()]
            self.assertEqual(children[0], row)
            self.assertEqual(children[1]["job"], "502")


if __name__ == "__main__":
    unittest.main()
