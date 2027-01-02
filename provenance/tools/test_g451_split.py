"""G451 schedule and provenance tests. No integrator runs here."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import unittest

import g451_birth_conditions as birth
import g451_remap_restart as guess
import test_zoom_z29_restart as direct
from zoom_resume import overlap, prepare

TOOLS = Path(__file__).resolve().parent
REPO = Path(os.environ.get("G451_SOURCE", TOOLS.parents[1]))
PIN = "2b1ca8a8aed75dbe9aab59ff796ba6ab4c5e69dc"


def manifest(directory, *paths):
    return "".join(f"{hashlib.sha256((directory / p).read_bytes()).hexdigest()}  {p}\n"
                   for p in paths)


class Split(direct.Redshift29Restart):
    def test_two_schedules(self):
        parent = self.parent("q")
        for mode, idx, step, target in (("z34", 5, 779, 1/35), ("z29_after_z34", 6, 866, 1/30)):
            policy = json.loads(subprocess.check_output(
                [sys.executable, "-sB", TOOLS/"zoom_resume.py", mode, "q", parent]))
            self.assertEqual((policy["expected_new_dumps"], policy["expected_backups"],
                              policy["scheduled_aout"]), (1, 0, target))
            old = (parent/"effective.nml").read_text()
            expected = old.replace(f"nrestart={idx-1}\n", f"nrestart={idx}\n").replace(
                f"nstepmax={(621 if idx == 5 else 779)+512}\n",
                f"nstepmax={step+512}\n").replace(
                f"aout={policy['start_aexp']:.17g}\n", f"aout={target:.17g}\n")
            self.assertEqual(Path("effective.nml").read_text(), expected)
            if idx == 5:
                parent = Path("bridge")
                (parent/"output_00006").mkdir(parents=True)
                (parent/"output_00006/data_00006.h5").write_bytes(b"test")
                Path("effective.nml").rename(parent/"effective.nml")
                (parent/"summary.json").write_text(json.dumps(
                    dict(model="q", step=866, aexp=target, checkpoint_bytes=4)))
                (parent/"policy.json").write_text(json.dumps(policy))
        for change in (dict(expected_backups=1), dict(start_aexp=1/39), dict(start_step=621)):
            p = parent/"policy.json"
            initial = p.read_text()
            p.write_text(json.dumps({**json.loads(initial), **change}))
            with self.assertRaises(AssertionError):
                prepare("q", parent, None, 6, 1/30)
            p.write_text(initial)

    def test_invalid_schedule(self):
        with self.assertRaises(ValueError):
            prepare("l", self.parent("l"), self.partner, 5, 1/35)
        q = self.parent("q")
        with self.assertRaises(ValueError):
            prepare("q", q, None, 5, 1/33)
        with (q/"effective.nml").open("a") as f:
            f.write("\nfbackup=2\n")
        with self.assertRaises(AssertionError):
            prepare("q", q, None, 5, 1/35)

    def test_routes(self):
        src = (TOOLS/"g451_resume.sbatch").read_text()
        script = 'set -eu\n' + src[src.index('rev=$1'):src.index('show(){')]
        script += 'echo "$previous $phase $readout $writeout $prepare $model $remap"'
        def route(args):
            return subprocess.run(["bash", "-c", script, "job", PIN, "g451", *args.split()],
                                  capture_output=True, text=True)
        for args, output in [
            ("--to-z34 1907888 q", "z39 z34 00005 00006 z34 q false"),
            ("--from-z34 103 q", "z34 z29 00006 00007 z29_after_z34 q false"),
            ("--from-z39 1804895 l 1907888", "z39 z29 00005 00006 z29 l false"),
            ("--from-z39 1907888 q --remap", "z39 z29 00005 00006 z29 q true")]:
            self.assertEqual(route(args).stdout.strip(), output)
        for args in ("--to-z34 1804893 q", "--to-z34 1804895 q", "--from-z34 103 l", "--from-z34 103 q --remap"):
            self.assertNotEqual(route(args).returncode, 0)

    def check_pair(self, split):
        base = Path.cwd()
        runs = base/"runs"
        prev = base/"analysis/prior"
        prev.mkdir(parents=True)
        def run(name, parent=None):
            d = runs/name
            d.mkdir(parents=True)
            (d/"checkpoint.sha256").write_text(name)
            (d/"summary.json").write_text("{}")
            (d/"inputs.sha256").write_text(manifest(d, parent/"checkpoint.sha256",
                    parent/"artifacts.sha256") if parent else "")
            (d/"artifacts.sha256").write_text(manifest(d, "inputs.sha256", "checkpoint.sha256", "summary.json"))
            return d
        l, q = run("g451_z39_l_1804895"), run("g451_z39_q_1907888")
        (prev/"job.sbatch").write_bytes(subprocess.check_output(
            ["git", "-C", REPO, "show", PIN+":provenance/tools/g451_pair_update.sbatch"]))
        (prev/"COMPLETE").write_text("G451_PAIR_VERIFIED z39\n")
        (prev/"revision.txt").write_text(PIN+"\n")
        (prev/"snapshots.txt").write_text(f"z39 {l}/output_00005/data_00005.h5 {q}/output_00005/data_00005.h5\n")
        (prev/"sources.sha256").write_text(manifest(prev, *[d/name for d in (l, q)
                                              for name in ("checkpoint.sha256", "artifacts.sha256")]))
        (prev/"sample.csv.gz").write_bytes(b"sample")
        (prev/"artifacts.sha256").write_text(manifest(prev, "job.sbatch", "revision.txt", "snapshots.txt",
                                                      "sources.sha256", "sample.csv.gz"))
        run("g451_z29_l_101", l)
        bridge = run("g451_z34_q_103", q) if split else q
        if split:
            (bridge/"COMPLETE").write_text("G451_Z34_VERIFIED q\n")
        run("g451_z29_q_102", bridge)
        src = (TOOLS/"g451_pair_update.sbatch").read_text()
        func = src[src.index("verify_restart_parent(){"):src.index("\nif [[ $stage == z39 || $stage == z29 || -n $pqnum")]+"\n"
        def check(mid):
            return subprocess.run(["bash", "-c", 'set -Eeuo pipefail\n'+func+'stage_live_pair prior "$pin"'],
                env=dict(os.environ, base=str(base), repo=str(REPO), pin=PIN, stage="z29", l="101",
                         q="102", mid=mid, pqnum=""), capture_output=True, text=True)
        mid = "103" if split else ""
        result = check(mid)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(Path("preceding.csv.gz").read_bytes(), b"sample")
        self.assertNotEqual(check("" if split else "103").returncode, 0)
        (bridge/"checkpoint.sha256").write_text("changed")
        self.assertNotEqual(check(mid).returncode, 0)

    def test_direct_pair(self):
        self.check_pair(False)

    def test_split_pair(self):
        self.check_pair(True)

    @unittest.skipUnless("G451_ARCHIVE" in os.environ, "requires archived Grammar fixtures")
    def test_native_restart_and_solver(self):
        runs = Path(os.environ["G451_ARCHIVE"])
        prior = runs/"zoom_q_aout_1804858"
        replay = overlap("q", (prior/"fresh/rank_0.log").read_text(), (prior/"restart/rank_0.log").read_text(),
                         prior/"fresh/output_00001/data_00001.h5", stopped_at_output=True)
        print("Archived scheduled stop", json.dumps(replay, allow_nan=False))
        trial = runs/"g451_regrid_ElCtgaDb/remap"
        run = Path("g451_z29_q_102")
        run.mkdir()
        for p in (trial/"ramses_final3d", trial/"rank_0.log", TOOLS/"zoom_hydro_runtime.sh"):
            (run/p.name).symlink_to(p)
        choice = dict(sha256=guess.TRIAL, switches=list(guess.SWITCHES), benchmark=1860437,
                      parent="g451_z39_q_1907888", counts=dict(particles=0, active_stars=0, cumulative_births=0, sinks=0))
        (run/"guess.json").write_text(json.dumps(choice))
        result = guess.audit((run/"rank_0.log").read_text(), choice)
        (run/"guess_result.json").write_text(json.dumps(result))
        birth.check_binary(run, "q")
        (run/"guess_result.json").write_text("{}")
        with self.assertRaisesRegex(ValueError, "iteration counts"):
            birth.check_binary(run, "q")
        choice["counts"]["active_stars"] = 1
        (run/"guess.json").write_text(json.dumps(choice))
        with self.assertRaisesRegex(ValueError, "initial guesses"):
            birth.check_binary(run, "q")


if __name__ == "__main__":
    unittest.main()
