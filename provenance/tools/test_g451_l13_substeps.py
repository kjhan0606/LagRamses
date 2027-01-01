"""Exercise repeated paired restarts when a science output will not fit."""
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from g451_budget import interval
from g451_l13_continue import L13, MAX_HOURS
from g451_l13_history import EPOCHS, history
from g451_l13_restart import L12_Z49, Q_PARTICLE_SLOTS_PER_RANK, fixed_epoch, setting
from test_g451_l13_restart import LCDM


def timing(_path, model, _number, bill, saved, _ranks, step, a):
    background = dict(omega_m=.315 if model == "l" else .0493017, omega_k=0.)
    background["omega_l"] = 1 - background["omega_m"]
    elapsed = int(bill["ElapsedRaw"])
    steps = saved["step"] - step
    advance = interval(model, a, saved["aexp"], background) / steps
    windows = {n: dict(advance=advance, step_s=elapsed/steps) for n in (4, 12)}
    return dict(a=saved["aexp"], first_s=900., after_endpoint_s=120.), windows, background


class SharedContinuation(unittest.TestCase):
    def test_repeated_intermediate_restarts_reach_the_common_science_epoch(self):
        phases = ("epoch", "z71", "z49", "z39", "z29", "z24", "z19", "z14", "z9", "z7",
                  "z4", "z3", "z2", "z1")
        for target, predecessors in (("z49", phases[:2]), ("z0", phases)):
            with self.subTest(target=target):
                self.check_repeated_restarts(target, predecessors)

    def check_repeated_restarts(self, target, phases):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            inputs = root / "initial_conditions/g451_reader_inputs_1001"
            inputs.mkdir(parents=True)
            capacity = dict(target="g451", initial_ic_levels=[8, 13], initial_lcdm_hierarchy={"cdm": 10})
            (inputs / "capacity.json").write_text(json.dumps(capacity))
            runs = root / "runs"
            accounting = {}

            def checkpoint(label, model, job, number, saved, policy, elapsed, deck):
                run = runs / f"g451_l13_{label}_{model}_{job}"
                output = run / f"output_{number:05d}"
                output.mkdir(parents=True)
                (run / "summary.json").write_text(json.dumps(dict(model=model, checkpoint_bytes=128, **saved)))
                (run / "policy.json").write_text(json.dumps(policy))
                (run / "effective.nml").write_text(deck)
                if model == "q":
                    # The first partial interval encounters mesh changes.
                    # Later timings already include their cost.
                    indices = range(saved["step"]-13,saved["step"]) if label=="z49-part" else ()
                    (run / "rank_0.log").write_text("".join(
                        f" RAR_QUMOND_MPI_REGRID_V1 {i} -60.0\n" for i in indices))
                matter = .315 if model == "l" else .0493017
                (output / f"info_{number:05d}.txt").write_text(
                    f"aexp={saved['aexp']}\nomega_m={matter}\nomega_k=0\nomega_l={1-matter}\n")
                ranks = str(L13[model][0])
                row = dict(State="COMPLETED", ExitCode="0:0", AllocCPUS=ranks, NTasks=ranks,
                           ElapsedRaw=str(elapsed), MaxRSS="6000000K")
                accounting[job] = accounting[job + ".0"] = row
                return run

            target_a = EPOCHS[target]
            part_label = f"{target}-part"
            for i, model in enumerate("lq", 1):
                if target == "z49":
                    reference = runs / f"g451_step621_{model}_{L12_Z49[model]}"
                    reference.mkdir(parents=True)
                    state = dict(model=model, step=772 if model == "l" else 621, aexp=target_a)
                    (reference / "summary.json").write_text(json.dumps(state))
                for number, label in enumerate(phases, 1):
                    text = LCDM
                    if model == "q":
                        text = text.replace("use_mond=.false.", "use_mond=.true.")
                    if number >= 4:
                        text = text.replace("slope_type=1", "slope_type=9").replace(
                            "riemann='hllc'", "riemann='llf'")
                    a = EPOCHS[label]
                    job = str(2000 + 10*number + i)
                    state = dict(aexp=a, step=number*160)
                    limit = state["step"] + 100
                    policy = dict(nstepmax=limit, scheduled_aout=a, output_number=number,
                                  input_number=number-1)
                    if number > 1:
                        policy.update(parent=str(parent), parent_job=previous_job,
                                      start_aexp=previous["aexp"], start_step=previous["step"])
                    deck = (text.replace("nrestart=0", f"nrestart={number-1}")
                            .replace("nstepmax=1024", f"nstepmax={limit}")
                            .replace(f"aout={EPOCHS['epoch']:.17g}", f"aout={a:.17g}")
                            .replace("outformat='hdf5'", "outformat='hdf5'\n informat=\"hdf5\""))
                    parent = checkpoint(label, model, job, number, state, policy, 165000, deck)
                    if number == 1:
                        (parent / "capacity.json").write_text(json.dumps(capacity))
                    previous_job, previous = job, state

            previous_a = EPOCHS[phases[-1]]
            parts = 0
            tip = 2000 + 10*len(phases)
            left, right = str(tip+1), str(tip+2)
            destination = target
            occupied = 0 if target == "z49" else 1024
            with (patch("g451_l13_restart.check_snapshot", return_value={"max_particles_per_rank": occupied}),
                  patch("g451_l13_restart.measured_series", side_effect=timing),
                  patch("g451_l13_restart.shutil.disk_usage", return_value=SimpleNamespace(free=2**40))):
                for segment in range(1, 9):
                    plan = fixed_epoch(root, "1001", left, right, accounting, root, destination=destination)
                    self.assertTrue(plan["ready"])
                    label = plan["output_label"]
                    a = plan["models"]["l"]["scheduled_aout"]
                    self.assertGreater(a, previous_a)
                    self.assertEqual(a, plan["models"]["q"]["scheduled_aout"])
                    if label == part_label:
                        parts += 1
                        self.assertLess(a, target_a)
                        self.assertEqual(plan["science_target_forecast"]["aout"], target_a)
                        self.assertTrue(any(not row["passes_time"]
                                            for row in plan["science_target_forecast"]["models"].values()))
                    left, right = str(3000+segment*10+1), str(3000+segment*10+2)
                    for model, job in zip("lq", (left, right), strict=True):
                        row = plan["models"][model]
                        deck = (root / f"{model}.nml").read_text()
                        self.assertEqual(float(setting(deck, "aout")), a)
                        self.assertEqual(setting(deck, "noutput"), "1")
                        self.assertEqual(row["backups"], 0)
                        self.assertLessEqual(row["requested_hours"], MAX_HOURS)
                        if model == "q":
                            slots_per_rank = int(setting(deck, "nparttot")) // L13[model][0]
                            self.assertGreaterEqual(slots_per_rank, max(Q_PARTICLE_SLOTS_PER_RANK, 2 * occupied))
                        step = row["start_step"] + row["estimated_steps"]
                        elapsed = math.ceil(row["estimated_hours"] * 3600)
                        checkpoint(label, model, job, row["output_number"], dict(aexp=a, step=step),
                                   row, elapsed, deck)
                    if label == target:
                        self.assertEqual(a, target_a)
                        self.assertGreaterEqual(parts, 2)
                        for model, job in zip("lq", (left, right), strict=True):
                            number, ancestors = history(runs, target, model, job)
                            self.assertEqual(number, len(phases) + segment)
                            self.assertEqual([label for label, _ in ancestors[1:parts+1]], [part_label] * parts)
                        return
                    previous_a, destination = a, f"{target}-continue"
            self.fail(f"The paired controller never scheduled {target}")


if __name__ == "__main__":
    unittest.main()
