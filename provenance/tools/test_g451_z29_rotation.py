"""Replay the z=39 dispatcher with a mock scheduler and check the z=29 observer."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from g451_forward import dispatch, restart
from g451_z29_rotation import next_pair

OWNER = "1914530"
PIN = "8764a176dc621ac37f10b2e28d8b329feb454d72"


def replay(reuse):
    parents = {"l": "1913267", "q": "1910324"}
    models = {m: dict(policy=dict(reader_ranks=restart.LAYOUT[m][3], input_number=5, scheduled_aout=1/30),
                      effective_sha256="1"*64, resources=dict(expected_hours=2, stress_hours=3))
              for m in parents}
    plan = dict(models=models, source_z=39, paired_analysis=OWNER, mode="--same-z39", parents=parents)
    ids = iter(map(str, range(123400, 123420)))
    with TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
        claim = Path(tmp) / "claim"
        jobs = dispatch(PIN, OWNER, 39, parents, OWNER, PIN, plan, claim, lambda argv: next(ids),
                        reused_q="1913546" if reuse else None)
        rows = [json.loads(line) for line in (claim / "children.jsonl").read_text().splitlines()]
    return plan, jobs, rows


class TestRegistration(unittest.TestCase):
    def test_tracks_both_paths(self):
        for reuse in (True, False):
            plan, jobs, rows = replay(reuse)
            self.assertEqual(jobs["q"] == "1913546", reuse)
            self.assertEqual(next_pair(plan, jobs, rows, OWNER, PIN), jobs["pair"])

    def test_finished_writer_is_an_input_without_a_live_dependency(self):
        plan, jobs, rows = replay(True)
        receipt = "c"*64
        plan["qumond_advance"] = dict(job=jobs["q"], reused=True, state="COMPLETED",
                                       checkpoint_manifest_sha256=receipt)
        q, = [row for row in rows if row["role"] == "q"]
        q["checkpoint_manifest_sha256"] = receipt
        pair, = [row for row in rows if row["role"] == "pair"]
        pair["argv"] = [s.removesuffix(":"+jobs["q"]) if s.startswith("--dependency=") else s
                        for s in pair["argv"]]
        self.assertEqual(next_pair(plan, jobs, rows, OWNER, PIN), jobs["pair"])
        for key, bad in (("job","999"), ("state","RUNNING"), ("reused",False),
                         ("checkpoint_manifest_sha256","d"*64)):
            bogus = plan | {"qumond_advance": plan["qumond_advance"] | {key:bad}}
            with self.assertRaises(ValueError):
                next_pair(bogus, jobs, rows, OWNER, PIN)
        del plan["qumond_advance"]
        with self.assertRaises(ValueError):
            next_pair(plan, jobs, rows, OWNER, PIN)
        del q["checkpoint_manifest_sha256"]
        with self.assertRaises(ValueError):
            next_pair(plan, jobs, rows, OWNER, PIN)

    def test_rejects_wrong_parent_and_epoch(self):
        for key, value in (("source_z", 29), ("parents", {"l": "1804895", "q": "1910324"})):
            plan, jobs, rows = replay(True)
            plan[key] = value
            with self.assertRaises(ValueError):
                next_pair(plan, jobs, rows, OWNER, PIN)
        plan, jobs, rows = replay(True)
        plan["models"]["q"]["policy"]["scheduled_aout"] = .025
        with self.assertRaises(ValueError):
            next_pair(plan, jobs, rows, OWNER, PIN)

    def test_rejects_mixed_writers_and_duplicate_registration(self):
        for case in ("writer", "dependency", "pair", "duplicate"):
            plan, jobs, rows = replay(False)
            pair, = [row for row in rows if row["role"] == "pair"]
            if case == "writer":
                pair["argv"][-1] = "1913546"
            elif case == "dependency":
                pair["argv"] = [s for s in pair["argv"] if not s.startswith("--dependency=")]
            elif case == "pair":
                jobs["pair"] = "123499"
            else:
                rows.append(pair)
            with self.assertRaises(ValueError):
                next_pair(plan, jobs, rows, OWNER, PIN)
