"""Check L13 restart clocks, allocation, and writer identity."""
from contextlib import ExitStack
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py
import numpy as np

import g451_writer
from g451_budget import interval
from g451_l13_continue import L13
from g451_l13_history import EPOCHS, at_epoch
from g451_l13_restart import (
    L12, L12_NEXT, L12_REFERENCES, L12_Z49, L13_SINK_CAPACITY, Q_PARTICLE_SLOTS_PER_RANK, cost, fixed_epoch, forecast_restart,
    projection_decision, qumond_regrid_rate,
    particle_workspace, plan, restart_deck, setting, sink_workspace,
)


A0 = 0.011699877790578905
A1 = 0.01387312356273937
A49 = 0.020007157295233967
A59 = 0.016713407728917315
MASS_CUT_L12 = 2.45486929391821240e-11
MASS_CUT_L13 = MASS_CUT_L12 / 8
LCDM = f"""&RUN_PARAMS
 cosmo=.true.
 hydro=.true.
 poisson=.true.
 sink=.true.
 rt=.false.
 radiation_transport='none'
 nrestart=0
 nstepmax=1024
 use_mond=.false.
 use_fftw=.true.
 levelmin=8
 levelmax=20
 nparttot=4194304
 npartmax_auto=.false.
 rar_birth_level=20
 noutput=1
 aout={A0:.17g}
 match_aout=.true.
 tout=1.0d100
 foutput=1000000000
 fbackup=1000000000
 outformat='hdf5'
 slope_type=1
 riemann='hllc'
 sink_AGN=.true.
 agn=.true.
 cooling=.true.
 haardt_madau=.true.
 metal=.true.
 dust_mass_enabled=.false.
 abort_on_mg_nonconvergence=.true.
 eps_star=0.01
 mass_cut_refine={MASS_CUT_L13:.17e}
 feedback_mode='channel_resolved', fate_policy='user_selected_model_v1',
/
&SINK_PARAMS
 nsinkmax=8
/
"""


class L13Restart(unittest.TestCase):
    def test_deck_updates_the_clocks_and_input_format_only(self):
        previous = dict(aexp=A0, step=392)
        for model, old in (("l", LCDM), ("q", LCDM.replace("use_mond=.false.", "use_mond=.true."))):
            with self.subTest(model=model):
                new = restart_deck(old, model, previous, A1, 1000)
                changed = dict(nrestart="1", nstepmax="1000", aout=f"{A1:.17g}", informat='"hdf5"')
                for key, value in changed.items():
                    self.assertEqual(setting(new, key), value)
                def preserved(text):
                    return [row for row in text.splitlines()
                            if row.strip().split("=")[0] not in changed]

                self.assertEqual(preserved(new), preserved(old))
                present = restart_deck(new, model, dict(aexp=A1, step=595), 1., 1300,
                                       number=2, parent_limit=1000)
                self.assertEqual(float(setting(present, "aout")), 1.)
                self.assertEqual(setting(present, "noutput"), "1")
                with self.assertRaisesRegex(ValueError, "target clock"):
                    restart_deck(new, model, dict(aexp=A1, step=595), 1.01, 1300,
                                 number=2, parent_limit=1000)
        for original, invalid in (("noutput=1", "noutput=2"), ("rt=.false.", "rt=.true."),
                                  ("foutput=1000000000", "foutput=10")):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                restart_deck(LCDM.replace(original, invalid), "l", previous, A1, 1000)

    def test_sink_workspace_grows_without_changing_feedback(self):
        capacity, extra = sink_workspace(LCDM, 13)
        self.assertEqual(capacity, L13_SINK_CAPACITY)
        self.assertEqual(extra, (2000 - 8) * 8192 / 1024**3)
        previous = dict(aexp=A0, step=392)
        original = restart_deck(LCDM, "l", previous, A1, 1000)
        expanded = restart_deck(LCDM, "l", previous, A1, 1000, sink_capacity=capacity)
        self.assertEqual(expanded.replace(f"nsinkmax={capacity}", "nsinkmax=8"), original)
        self.assertEqual(sink_workspace(expanded, 13), (capacity, 0.))
        self.assertEqual(sink_workspace(LCDM, 12), (8, 0.))
        with self.assertRaisesRegex(ValueError, "cannot reduce"):
            restart_deck(LCDM, "l", previous, A1, 1000, sink_capacity=4)

    def test_qumond_particle_workspace_sizes_the_busiest_rank(self):
        deck = LCDM.replace("use_mond=.false.", "use_mond=.true.")
        total, reserve = particle_workspace(deck, "q", 13, 64, 0)
        self.assertEqual(total, 64 * Q_PARTICLE_SLOTS_PER_RANK)
        self.assertEqual(reserve, (Q_PARTICLE_SLOTS_PER_RANK - 65536) * 256 / 1024**3)
        larger = deck.replace("nparttot=4194304", f"nparttot={total}")
        self.assertEqual(particle_workspace(larger, "q", 13, 64, 100_000), (total, 0.))
        self.assertEqual(particle_workspace(larger, "q", 13, 64, 700_000)[0], 64 * 1_400_000)
        for model, finest in (("l", 13), ("q", 12)):
            self.assertEqual(particle_workspace(deck, model, finest, 64, None), (None, 0.))
        for invalid in (None, 65537):
            with self.assertRaisesRegex(ValueError, "occupancy disagrees"):
                particle_workspace(deck, "q", 13, 64, invalid)
        previous = dict(aexp=A0, step=392)
        parent = restart_deck(deck, "q", previous, A1, 1000)
        updated = restart_deck(deck, "q", previous, A1, 1000, particle_total=total)
        self.assertEqual(updated.replace(f"nparttot={total}", "nparttot=4194304"), parent)

    def test_projection_decision_distinguishes_the_first_curves_from_low_acceleration(self):
        base = dict(stage="l13-z19", status="evaluated", common_projected_inclinations_deg=[60])
        low = dict(reference_gbar_m_s2=1.2e-10, intervals=[], common_projected_inclinations_deg=[])
        report = dict(base, outward_low_acceleration=low)
        self.assertEqual(projection_decision(report, "z19"), "common_rotation_only")
        low["intervals"].append(dict(gbar_bounds_m_s2=[8.e-11, 1.2e-10], inclinations_deg=[60]))
        low["common_projected_inclinations_deg"] = [60]
        self.assertEqual(projection_decision(report, "z19"), "outward_low_acceleration")
        low["common_projected_inclinations_deg"] = [75]
        with self.assertRaisesRegex(ValueError, "interval evidence"):
            projection_decision(report, "z19")
        low.update(intervals=[], common_projected_inclinations_deg=[])
        report.update(status="no_common_acceleration_interval", common_projected_inclinations_deg=[])
        self.assertEqual(projection_decision(report, "z19"), "no_matched_projection")

    def test_forecast_uses_measured_intervals_and_headroom(self):
        previous = dict(aexp=A0, step=350, checkpoint_bytes=80 * 1024**3)
        first = dict(aexp=A0, step=175, checkpoint_bytes=20 * 1024**3)
        next_epoch = dict(aexp=A1, step=365, checkpoint_bytes=21 * 1024**3)
        high = dict(elapsed_s=72_000, peak_rank_gib=10.)
        ratio = cost(previous, first, next_epoch, high, {"elapsed_s": 36_000},
                     {"elapsed_s": 39_600}, 16)
        self.assertEqual(ratio["estimated_hours"], 22.)
        self.assertEqual(ratio["requested_hours"], 33)
        self.assertEqual(ratio["estimated_steps"], 380)
        self.assertEqual(ratio["nstepmax"], 920)
        self.assertEqual(ratio["estimated_dump_bytes"], 84 * 1024**3)
        self.assertTrue(ratio["passes_time"])
        self.assertTrue(ratio["passes_memory"])
        high.update(elapsed_s=144_000, peak_rank_gib=14.)
        oversized = cost(previous, first, next_epoch, high, {"elapsed_s": 36_000},
                         {"elapsed_s": 39_600}, 16)
        self.assertFalse(oversized["passes_time"])
        self.assertFalse(oversized["passes_memory"])

    def test_forecast_can_land_on_the_present_epoch(self):
        initial = dict(aexp=.5, step=200, checkpoint_bytes=64)
        parent = dict(aexp=2/3, step=400, checkpoint_bytes=80)
        recent = dict(elapsed_s=36000, peak_rank_gib=10.)
        for model, matter in (("l", .315), ("q", .0493)):
            background = dict(omega_m=matter, omega_k=0., omega_l=1.-matter)
            with self.subTest(model=model):
                forecast = forecast_restart(model, initial, parent, recent, background, 1., 24)
                self.assertTrue(forecast["passes_time"])
                self.assertGreater(forecast["estimated_steps"], 0)
                with self.assertRaisesRegex(ValueError, "completed L13 interval"):
                    forecast_restart(model, initial, parent, recent, background, 1.01, 24)

    @staticmethod
    def synthetic_interval(_path, model, _number, bill, state, _ranks, step, epoch):
        matter = .315 if model == "l" else .0493017
        background = dict(omega_m=matter, omega_k=0., omega_l=1.-matter)
        steps = state["step"] - step
        seconds = int(bill["ElapsedRaw"])
        advance = interval(model, epoch, state["aexp"], background) / steps
        records = dict(a=state["aexp"], first_s=seconds/steps, after_endpoint_s=0.)
        return records, {n: dict(step_s=seconds/steps, advance=advance) for n in (4, 12)}, background

    def test_both_models_use_one_identical_planned_epoch(self):
        jobs = {"l": "2001", "q": "2002"}
        table = {}

        def archive(directory, state):
            directory.mkdir(parents=True, exist_ok=True)
            (directory / "summary.json").write_text(json.dumps(state))

        def account(job, ranks):
            row = dict(State="COMPLETED", ExitCode="0:0", AllocCPUS=str(ranks),
                       ElapsedRaw="36000", NTasks=str(ranks), MaxRSS="8000000K")
            table[job] = table[job + ".0"] = row

        with TemporaryDirectory() as folder:
            root = Path(folder)
            inputs = root / "initial_conditions/g451_reader_inputs_2000"
            inputs.mkdir(parents=True)
            capacity = dict(target="g451", initial_ic_levels=[8, 13], initial_lcdm_hierarchy={"cdm": 1234})
            (inputs / "capacity.json").write_text(json.dumps(capacity))
            for model, job in jobs.items():
                _, first_id, low_ranks = L12[model]
                last_id = L12_NEXT[model]
                target = A1 if model == "q" else A1 + 7.e-18
                archive(root / "runs" / f"g451_epoch_{model}_{first_id}",
                        dict(model=model, aexp=A0, step=160, checkpoint_bytes=16))
                archive(root / "runs" / f"g451_resume_{model}_{last_id}",
                        dict(model=model, aexp=target, step=320, checkpoint_bytes=16))
                parent = root / "runs" / f"g451_l13_epoch_{model}_{job}"
                archive(parent, dict(model=model, aexp=A0, step=350, checkpoint_bytes=64))
                (parent / "capacity.json").write_text(json.dumps(capacity))
                text = LCDM if model == "l" else LCDM.replace("use_mond=.false.", "use_mond=.true.")
                (parent / "effective.nml").write_text(text)
                account(job, L13[model][0])
                account(first_id, low_ranks)
                account(last_id, low_ranks)
                low = root / "runs" / f"g451_l12_epoch_{model}_{int(job)+10}"
                archive(low, dict(model=model, aexp=A0, step=165, checkpoint_bytes=16))
                (low / "effective.nml").write_text(text)
                (low / "reader.json").write_text(json.dumps(dict(
                    model=model, initial_max_level=12, inventory_cdm_count=111 if model == "l" else 0)))
                (low / "policy.json").write_text(json.dumps(dict(
                    ranks=low_ranks, output_number=1, matched_aexp=A0,
                    allocated_gib_per_rank=20 if model == "l" else 16)))
                account(str(int(job)+10), low_ranks)
            with (patch("g451_l13_restart.check_snapshot", return_value={"step": 350, "max_particles_per_rank": 0}),
                  patch("g451_l13_restart.shutil.disk_usage",
                        return_value=type("Space", (), {"free": 20 * 1024**3})())):
                result = plan(root, "2000", "2001", "2002", table, root)
                self.assertTrue(result["ready"])
                for model in jobs:
                    arm = result["models"][model]
                    self.assertEqual(arm["scheduled_aout"], A1)
                    self.assertEqual(arm["sink_capacity"], L13_SINK_CAPACITY)
                    self.assertGreater(arm["sink_extra_gib_per_rank"], 0.)
                    self.assertEqual(setting((root / f"{model}.nml").read_text(), "nsinkmax"),
                                     str(L13_SINK_CAPACITY))
                    self.assertEqual(arm["dumps"], 1)
                    self.assertEqual(arm["backups"], 0)
                    self.assertEqual(float(setting((root / f"{model}.nml").read_text(), "aout")), A1)
                qplan = result["models"]["q"]
                self.assertEqual(qplan["nparttot"], 64 * Q_PARTICLE_SLOTS_PER_RANK)
                self.assertGreater(qplan["particle_extra_gib_per_rank"], 0.)
                self.assertEqual(int(setting((root / "q.nml").read_text(), "nparttot")), qplan["nparttot"])
                self.assertIsNone(result["models"]["l"]["nparttot"])

                control = plan(root, "2000", "2011", "2012", table, root, initial_level=12)
                self.assertTrue(control["ready"])
                for model, row in control["models"].items():
                    self.assertEqual(row["expected_cdm"], 111 if model == "l" else 0)
                    self.assertEqual(row["ranks"], L12[model][2])
                    self.assertEqual(row["periodic_steps"], 10**9)
                    self.assertEqual((row["dumps"], row["backups"]), (1, 0))
                    self.assertEqual((row["input_number"], row["output_number"]), (1, 2))
                    self.assertEqual((row["sink_capacity"], row["sink_extra_gib_per_rank"]), (8, 0.))
                    self.assertEqual(row["parent_marker"], f"G451_L12_EPOCH_VERIFIED {model}")
                    self.assertIn("measured_l12", row)
                    self.assertEqual(float(setting((root / f"{model}.nml").read_text(), "aout")), A1)
                def write_background(directory, number, model, aexp):
                    output = directory / f"output_{number:05d}"
                    output.mkdir()
                    om = .315 if model == "l" else .0493017
                    (output / f"info_{number:05d}.txt").write_text(
                        f"aexp = {aexp}\nomega_m = {om}\nomega_k = 0\nomega_l = {1.-om}\n")

                for model, job in jobs.items():
                    write_background(root / "runs" / f"g451_l13_epoch_{model}_{job}", 1, model, A0)
                table["2002.0"] = dict(table["2002.0"], ElapsedRaw="144000")
                with patch("g451_l13_restart.measured_series", side_effect=self.synthetic_interval):
                    partial = plan(root, "2000", "2001", "2002", table, root)
                    self.assertTrue(partial["ready"])
                    self.assertEqual(partial["output_label"], "z71-part")
                    partial_a = partial["models"]["q"]["scheduled_aout"]
                    self.assertLess(A0, partial_a)
                    self.assertLess(partial_a, A1)
                    for model, arm in partial["models"].items():
                        self.assertEqual(arm["scheduled_aout"], partial_a)
                        self.assertEqual((arm["noutput"], arm["backups"], arm["output_number"]), (1, 0, 2))
                        self.assertEqual(arm["parent_marker"], f"G451_L13_EPOCH_VERIFIED {model}")
                        saved_job = str(int(jobs[model]) + 2000)
                        saved = root / "runs" / f"g451_l13_z71-part_{model}_{saved_job}"
                        archive(saved, dict(model=model, aexp=partial_a,
                                           step=arm["start_step"] + arm["estimated_steps"], checkpoint_bytes=64))
                        (saved / "policy.json").write_text(json.dumps(arm))
                        (saved / "effective.nml").write_text((root / f"{model}.nml").read_text())
                        write_background(saved, 2, model, partial_a)
                        account(saved_job, L13[model][0])
                    final = fixed_epoch(root, "2000", "4001", "4002", table, root, destination="z71-continue")
                self.assertTrue(final["ready"])
                self.assertEqual(final["output_label"], "z71")
                for model, arm in final["models"].items():
                    self.assertEqual(arm["scheduled_aout"], A1)
                    self.assertEqual((arm["input_number"], arm["output_number"]), (2, 3))
                    self.assertEqual(arm["parent_marker"], f"G451_L13_Z71-PART_VERIFIED {model}")
                    self.assertEqual(arm["sink_capacity"], L13_SINK_CAPACITY)

                q_deck = root / "runs/g451_l13_epoch_q_2002/effective.nml"
                q_deck.write_text(q_deck.read_text().replace("slope_type=1", "slope_type=9"))
                with self.assertRaisesRegex(ValueError, "mismatched epochs or hydro transport"):
                    plan(root, "2000", "2001", "2002", table, root)

    def test_regrid_rate_uses_actual_window_and_excludes_shortened_step(self):
        with TemporaryDirectory() as tmp:
            log = Path(tmp)/"rank_0.log"
            timing = (None, {n:dict(step_s=170.97, advance=.0425) for n in (4,12)}, None)
            def changes(steps):
                log.write_text("".join(f" RAR_QUMOND_MPI_REGRID_V1 {i} -60.0\n" for i in steps))
                return qumond_regrid_rate(log, 320, timing)
            quiet = changes([306,319,320])
            self.assertAlmostEqual(quiet["seconds_per_clock"],438.96/.0425)
            self.assertEqual(quiet["windows"][12]["changed"],0)
            half = changes([307,308,309,310,315,318])
            self.assertEqual(half["windows"][12]["changed"],6)
            self.assertEqual(half["windows"][4]["changed"],2)
            self.assertAlmostEqual(half["windows"][4]["multiplier"],2*438.96/(438.96+170.97))
            self.assertIsNone(changes(range(307,319)))
            with self.assertRaisesRegex(ValueError,"Duplicate"):
                changes([307,307])

    def test_z49_restarts_both_z71_writers_on_one_clock(self):
        table = {}
        read_timing = self.synthetic_interval
        with TemporaryDirectory() as folder:
            root = Path(folder)
            inputs = root / "initial_conditions/g451_reader_inputs_2000"
            inputs.mkdir(parents=True)
            capacity = dict(target="g451", initial_ic_levels=[8, 13], initial_lcdm_hierarchy={"cdm": 1234})
            (inputs / "capacity.json").write_text(json.dumps(capacity))
            members = (("l", "3001", "2001", 772), ("q", "3002", "2002", 621))
            for model, job, first_job, reference_step in members:
                first = root / "runs" / f"g451_l13_epoch_{model}_{first_job}"
                parent = root / "runs" / f"g451_l13_z71_{model}_{job}"
                reference = root / "runs" / f"g451_step621_{model}_{L12_Z49[model]}"
                for directory, epoch, step, nbytes in (
                        (first, A0, 350, 64), (parent, A1, 590, 66),
                        (reference, A49 + (2e-17 if model == "l" else 0), reference_step, 16)):
                    directory.mkdir(parents=True)
                    state = dict(model=model, aexp=epoch, step=step, checkpoint_bytes=nbytes)
                    (directory / "summary.json").write_text(json.dumps(state))
                (first / "capacity.json").write_text(json.dumps(capacity))
                old_plan = dict(parent=str(first), parent_job=first_job, nstepmax=920,
                                start_step=350, start_aexp=A0, scheduled_aout=A1, output_number=2)
                (parent / "policy.json").write_text(json.dumps(old_plan))
                text = LCDM if model == "l" else LCDM.replace("use_mond=.false.", "use_mond=.true.")
                deck = restart_deck(text, model, dict(aexp=A0, step=350), A1, 920)
                (parent / "effective.nml").write_text(deck)
                info = parent / "output_00002/info_00002.txt"
                info.parent.mkdir()
                matter = .315 if model == "l" else .0493017
                info.write_text(f"aexp = {A1}\nomega_m = {matter}\nomega_k = 0\nomega_l = {1.-matter}\n")
                ranks = L13[model][0]
                table[job] = dict(State="COMPLETED", ExitCode="0:0", AllocCPUS=str(ranks), ElapsedRaw="36000")
                table[job + ".0"] = dict(table[job], NTasks=str(ranks), MaxRSS="8000000K")

            with (patch("g451_l13_restart.check_snapshot", return_value={"step": 590, "max_particles_per_rank": 0}),
                  patch("g451_l13_restart.measured_series", side_effect=read_timing),
                  patch("g451_l13_restart.qumond_regrid_rate", return_value=None),
                  patch("g451_l13_restart.shutil.disk_usage",
                        return_value=type("Space", (), {"free": 20 * 1024**3})())):
                result = fixed_epoch(root, "2000", "3001", "3002", table, root)
                self.assertTrue(result["ready"])
                for model, job, _, _ in members:
                    arm = result["models"][model]
                    self.assertEqual(arm["parent_job"], job)
                    self.assertEqual(arm["ranks"], L13[model][0])
                    self.assertEqual(arm["scheduled_aout"], A49)
                    self.assertEqual(arm["sink_capacity"], L13_SINK_CAPACITY)
                    self.assertEqual((arm["dumps"], arm["backups"]), (1, 0))
                    self.assertEqual((arm["input_number"], arm["output_number"]), (2, 3))
                    self.assertEqual(arm["parent_marker"], f"G451_L13_Z71_VERIFIED {model}")
                    deck = (root / f"{model}.nml").read_text()
                    self.assertEqual(setting(deck, "nrestart"), "2")
                    self.assertEqual(float(setting(deck, "aout")), A49)
                    self.assertEqual(setting(deck, "informat"), '"hdf5"')
                    self.assertEqual(int(setting(deck, "nstepmax")), arm["nstepmax"])

                for model, job in (("l", "3001"), ("q", "3002")):
                    arm = result["models"][model]
                    job_num = str(int(job) + 1000)
                    saved = root / "runs" / f"g451_l13_z49_{model}_{job_num}"
                    directory = saved / "output_00003"
                    directory.mkdir(parents=True)
                    (saved / "policy.json").write_text(json.dumps(arm))
                    (saved / "summary.json").write_text(json.dumps(dict(
                        model=model, aexp=A49, step=arm["start_step"] + arm["estimated_steps"], checkpoint_bytes=68)))
                    (saved / "effective.nml").write_text((root / f"{model}.nml").read_text())
                    old_info = Path(arm["parent"]) / "output_00002/info_00002.txt"
                    info = old_info.read_text().replace(f"aexp = {A1}", f"aexp = {A49}")
                    (directory / "info_00003.txt").write_text(info)
                    table[job_num] = dict(table[job])
                    table[job_num + ".0"] = dict(table[job + ".0"])

                evolved = fixed_epoch(root, "2000", "4001", "4002", table, root, destination="z39")
                self.assertTrue(evolved["ready"])
                self.assertEqual(evolved["parent_hydro_transport"], ["'hllc'", "1"])
                self.assertEqual(evolved["hydro_transport"], ["'llf'", "9"])
                for model in "lq":
                    arm = evolved["models"][model]
                    self.assertEqual((arm["input_number"], arm["output_number"]), (3, 4))
                    self.assertEqual(arm["sink_capacity"], L13_SINK_CAPACITY)
                    self.assertEqual(arm["sink_extra_gib_per_rank"], 0.)
                    self.assertEqual(arm["parent_marker"], f"G451_L13_Z49_VERIFIED {model}")
                    self.assertEqual(arm["scheduled_aout"], .025)
                    deck = (root / f"{model}.nml").read_text()
                    self.assertEqual(setting(deck, "nrestart"), "3")
                    self.assertEqual(float(setting(deck, "aout")), .025)
                    self.assertEqual([setting(deck, key) for key in ("riemann", "slope_type")],
                                     arm["hydro_transport"])

                def slower_recent_updates(*args):
                    records, windows, background = read_timing(*args)
                    for window in windows.values():
                        window["step_s"] *= 12
                    return records, windows, background
                with patch("g451_l13_restart.measured_series", side_effect=slower_recent_updates):
                    partial = fixed_epoch(root, "2000", "4001", "4002", table, root, destination="z39")
                self.assertTrue(partial["ready"])
                self.assertEqual(partial["output_label"], "z39-part")
                self.assertTrue(A49 < partial["models"]["l"]["scheduled_aout"] < EPOCHS["z39"])
                self.assertEqual(partial["parent_hydro_transport"], ["'hllc'", "1"])
                for model, arm in partial["models"].items():
                    deck = (root / f"{model}.nml").read_text()
                    self.assertEqual([setting(deck, k) for k in ("riemann", "slope_type")], ["'llf'", "9"])
                    self.assertEqual(arm["scheduled_aout"], partial["models"]["l"]["scheduled_aout"])

                table["3002.0"]["ElapsedRaw"] = "144000"
                too_slow = fixed_epoch(root, "2000", "3001", "3002", table, root)
                self.assertTrue(too_slow["ready"])
                self.assertEqual(too_slow["output_label"], "z49-part")
                self.assertFalse(too_slow["science_target_forecast"]["models"]["q"]["passes_time"])
                self.assertTrue(all(arm["passes_time"] for arm in too_slow["models"].values()))

                table["3002.0"]["ElapsedRaw"] = "36000"
                table["3001.0"]["ElapsedRaw"] = "66848"
                direct = fixed_epoch(root, "2000", "3001", "3002", table, root)
                self.assertFalse(direct["ready"])
                self.assertFalse(direct["models"]["l"]["passes_time"])
                for model, job, step in (("l", "1804770", 572), ("q", "1804769", 480)):
                    reference = root / "runs" / f"g451_extend_{model}_{job}"
                    archive = dict(model=model, aexp=A59, step=step, checkpoint_bytes=66)
                    reference.mkdir()
                    (reference / "summary.json").write_text(json.dumps(archive))

                split = fixed_epoch(root, "2000", "3001", "3002", table, root, destination="z59")
                self.assertTrue(split["ready"])
                self.assertEqual(split["remaining_after_intermediate"]["target_a"], A49)
                self.assertTrue(all(row["passes_time"]
                                    for row in split["remaining_after_intermediate"]["models"].values()))
                self.assertGreater(split["required_free_bytes"], direct["required_free_bytes"])
                def save_pair(plan, label, base_job):
                    for i, model in enumerate("lq", start=1):
                        job = str(base_job + i)
                        arm = plan["models"][model]
                        folder = root / "runs" / f"g451_l13_{label}_{model}_{job}"
                        n = arm["output_number"]
                        directory = folder / f"output_{n:05d}"
                        directory.mkdir(parents=True)
                        (folder / "policy.json").write_text(json.dumps(arm))
                        state = dict(model=model, aexp=arm["scheduled_aout"],
                                     step=arm["start_step"] + arm["estimated_steps"], checkpoint_bytes=68)
                        (folder / "summary.json").write_text(json.dumps(state))
                        (folder / "effective.nml").write_text((root / f"{model}.nml").read_text())
                        matter = .315 if model == "l" else .0493017
                        (directory / f"info_{n:05d}.txt").write_text(
                            f"aexp={state['aexp']}\nomega_m={matter}\nomega_k=0\nomega_l={1-matter}\n")
                        bill = table[str(3000+i)]
                        table[job] = dict(bill, ElapsedRaw="54000")
                        table[job + ".0"] = dict(table[str(3000+i) + ".0"], ElapsedRaw="54000")
                for base_job, label, destination, target, count in (
                        (5000, "z59", "z49-tail", A49, 4), (6000, "z49", "z39", 1 / 40, 5),
                        (7000, "z39", "z29", 1 / 30, 6)):
                    save_pair(split, label, base_job)
                    split = fixed_epoch(root, "2000", str(base_job+1), str(base_job+2),
                                        table, root, destination=destination)
                    self.assertTrue(split["ready"])
                    for arm in split["models"].values():
                        self.assertEqual(arm["scheduled_aout"], target)
                        self.assertEqual((arm["input_number"], arm["output_number"]), (count-1, count))
                self.assertEqual(split["parent_hydro_transport"], ["'llf'", "9"])
                self.assertEqual(split["hydro_transport"], ["'llf'", "9"])

                for job in ("7001", "7002"):
                    table[job + ".0"]["ElapsedRaw"] = "120000"
                direct = fixed_epoch(root, "2000", "7001", "7002", table, root, destination="z29")
                self.assertFalse(direct["ready"])
                self.assertTrue(all(not row["passes_time"] for row in direct["models"].values()))
                midpoint = fixed_epoch(root, "2000", "7001", "7002", table, root, destination="z29-mid")
                self.assertTrue(midpoint["ready"])
                self.assertEqual(midpoint["remaining_after_intermediate"]["target_a"], 1 / 30)
                self.assertGreater(midpoint["required_free_bytes"], direct["required_free_bytes"])
                for model in "lq":
                    arm = midpoint["models"][model]
                    self.assertEqual(arm["scheduled_aout"], EPOCHS["z29-mid"])
                    self.assertLess(arm["estimated_hours"], 120000 / 3600)
                    self.assertEqual((arm["input_number"], arm["output_number"]), (5, 6))
                save_pair(midpoint, "z29-mid", 8000)
                final = fixed_epoch(root, "2000", "8001", "8002", table, root, destination="z29-tail")
                self.assertTrue(final["ready"])
                for model in "lq":
                    arm = final["models"][model]
                    self.assertEqual(arm["scheduled_aout"], 1 / 30)
                    self.assertEqual((arm["input_number"], arm["output_number"]), (6, 7))
                    self.assertEqual(arm["parent_marker"], f"G451_L13_Z29-MID_VERIFIED {model}")

                saved = root / "runs/g451_l13_z49_q_6002/policy.json"
                policy = json.loads(saved.read_text())
                policy["output_number"] = 3
                policy["input_number"] = 2
                saved.write_text(json.dumps(policy))
                with self.assertRaisesRegex(ValueError, "names a different parent"):
                    fixed_epoch(root, "2000", "6001", "6002", table, root, destination="z39")

                q_deck = root / "runs/g451_l13_z71_q_3002/effective.nml"
                q_deck.write_text(q_deck.read_text().replace('informat="hdf5"', 'informat="binary"'))
                with self.assertRaisesRegex(ValueError, "native HDF5 restart format"):
                    fixed_epoch(root, "2000", "3001", "3002", table, root)

    def test_l12_controls_resume_at_one_scale_factor_after_the_archived_time_limit(self):
        with TemporaryDirectory() as folder:
            base = Path(folder)
            runs = base / "runs"
            inputs = base / "initial_conditions/g451_reader_inputs_2000"
            inputs.mkdir(parents=True)
            (inputs / "capacity.json").write_text(json.dumps(dict(target="g451", initial_ic_levels=[8, 13])))
            table = {}

            def account(job, ranks, seconds):
                table[job] = dict(State="COMPLETED", ExitCode="0:0", AllocCPUS=str(ranks), ElapsedRaw=str(seconds))
                table[job + ".0"] = dict(table[job], NTasks=str(ranks), MaxRSS="8000000K")

            def checkpoint(run, summary, deck, number):
                out = run / f"output_{number:05d}"
                out.mkdir(parents=True)
                (run / "summary.json").write_text(json.dumps(summary))
                (run / "effective.nml").write_text(deck)
                matter = .315 if summary["model"] == "l" else .0493017
                (out / f"info_{number:05d}.txt").write_text(
                    f"aexp = {summary['aexp']}\nomega_m = {matter}\nomega_k = 0\nomega_l = {1.-matter}\n")

            for model, child, first in (("l", "3011", "2011"), ("q", "3012", "2012")):
                ranks = L12[model][2]
                cdm = 12_345 if model == "l" else 0
                gib = 20 if model == "l" else 16
                direct = LCDM if model == "l" else LCDM.replace("use_mond=.false.", "use_mond=.true.")
                start = dict(model=model, aexp=A0, step=175, checkpoint_bytes=640)
                root_run = runs / f"g451_l12_epoch_{model}_{first}"
                checkpoint(root_run, start, direct, 1)
                (root_run / "policy.json").write_text(json.dumps(dict(
                    output_number=1, ranks=ranks, allocated_gib_per_rank=gib, matched_aexp=A0)))
                (root_run / "reader.json").write_text(json.dumps(dict(
                    model=model, initial_max_level=12, inventory_cdm_count=cdm)))
                root_policy = dict(parent_job=first, parent=str(root_run), input_number=1, output_number=2,
                                   ranks=ranks, rank_gib=gib, expected_cdm=cdm, start_step=175,
                                   start_aexp=A0, scheduled_aout=A1, nstepmax=650)
                z71 = runs / f"g451_l12_z71_{model}_{child}"
                saved = dict(model=model, aexp=A1, step=350, checkpoint_bytes=640)
                restart = restart_deck(direct, model, start, A1, 650)
                checkpoint(z71, saved, restart, 2)
                (z71 / "policy.json").write_text(json.dumps(root_policy))
                account(child, ranks, 16000)

                archive_root = runs / f"g451_resume_{model}_{L12_NEXT[model]}"
                archive_root.mkdir()
                (archive_root / "summary.json").write_text(json.dumps(dict(
                    model=model, aexp=A1, step=365 if model == "l" else 320)))
                archive_end, end_step = L12_REFERENCES["z49"][1][model]
                archived = runs / f"g451_step621_{model}_{archive_end}"
                archived.mkdir()
                (archived / "summary.json").write_text(json.dumps(dict(model=model, aexp=A49, step=end_step)))
                archive_mid = L12_REFERENCES["z59"][1][model][0]
                for job, duration in zip((archive_mid, archive_end),
                                         (44709, 42619) if model == "l" else (54716, 62985), strict=True):
                    account(job, ranks, duration)

            with (patch("g451_l13_restart.check_snapshot", return_value={"step": 350}),
                  patch("g451_l13_restart.measured_series", side_effect=self.synthetic_interval),
                  patch("g451_l13_restart.shutil.disk_usage",
                        return_value=type("Space", (), {"free": 20 * 1024**3})())):
                split = fixed_epoch(base, "2000", "3011", "3012", table, base, initial_level=12)
                self.assertTrue(split["ready"])
                self.assertEqual(split["output_label"], "z49-part")
                aout = split["models"]["q"]["scheduled_aout"]
                self.assertLess(A1, aout)
                self.assertLess(aout, A49)
                self.assertGreater(split["science_target_forecast"]["models"]["q"]["requested_hours"], 46)
                for model, job in (("l", "4011"), ("q", "4012")):
                    arm = split["models"][model]
                    self.assertEqual(arm["scheduled_aout"], aout)
                    self.assertEqual(arm["parent_marker"], f"G451_L12_Z71_VERIFIED {model}")
                    self.assertEqual((arm["input_number"], arm["output_number"]), (2, 3))
                    self.assertEqual(arm["noutput"], 1)
                    self.assertEqual(arm["backups"], 0)
                    self.assertIn("measured_l12", arm)
                    self.assertEqual(arm["hydro_transport"], ["'hllc'", "1"])
                    self.assertEqual(arm["sink_capacity"], 8)
                    self.assertIsNone(arm["nparttot"])
                    run = runs / f"g451_l12_z49-part_{model}_{job}"
                    saved = dict(model=model, aexp=aout,
                                 step=arm["start_step"] + arm["estimated_steps"], checkpoint_bytes=650)
                    checkpoint(run, saved, (base / f"{model}.nml").read_text(), 3)
                    (run / "policy.json").write_text(json.dumps(arm))
                    account(job, arm["ranks"], 20000)
                final = fixed_epoch(base, "2000", "4011", "4012", table, base,
                                    initial_level=12, destination="z49-continue")
                self.assertTrue(final["ready"])
                self.assertEqual(final["output_label"], "z49")
                for model, arm in final["models"].items():
                    self.assertEqual(arm["scheduled_aout"], A49)
                    self.assertEqual((arm["input_number"], arm["output_number"]), (3, 4))
                    self.assertEqual(arm["parent_marker"], f"G451_L12_Z49-PART_VERIFIED {model}")
                    self.assertEqual(arm["hydro_transport"], ["'hllc'", "1"])

                for model, job in (("l", "5011"), ("q", "5012")):
                    arm = final["models"][model]
                    run = runs / f"g451_l12_z49_{model}_{job}"
                    summary = dict(model=model, aexp=A49, step=arm["start_step"] + arm["estimated_steps"],
                                   checkpoint_bytes=670)
                    checkpoint(run, summary, (base / f"{model}.nml").read_text(), 4)
                    (run / "policy.json").write_text(json.dumps(arm))
                    account(job, arm["ranks"], 2000)

                q39 = runs / "g451_z39_q_1910324"
                q39.mkdir()
                (q39 / "summary.json").write_text(json.dumps(dict(model="q", aexp=EPOCHS["z39"], step=779)))
                (q39 / "policy.json").write_text(json.dumps(dict(hydro_transport="llf_sonic_minmod", start_step=621)))
                account("1910324", 64, 22816)
                late = fixed_epoch(base, "2000", "5011", "5012", table, base,
                                   initial_level=12, destination="z39")
                self.assertTrue(late["ready"])
                self.assertEqual(late["output_label"], "z39")
                self.assertEqual(late["parent_hydro_transport"], ["'hllc'", "1"])
                self.assertEqual(late["hydro_transport"], ["'llf'", "9"])
                for model, arm in late["models"].items():
                    self.assertEqual(arm["scheduled_aout"], EPOCHS["z39"])
                    self.assertEqual((arm["input_number"], arm["output_number"]), (4, 5))
                    self.assertEqual(arm["parent_marker"], f"G451_L12_Z49_VERIFIED {model}")
                    self.assertEqual((arm["dumps"], arm["backups"]), (1, 0))
                    deck = (base / f"{model}.nml").read_text()
                    self.assertIn("riemann='llf'", deck)
                    self.assertIn("slope_type=9", deck)
                q_reference = late["models"]["q"]["archived_l12_rate"]["llf_reference"]
                self.assertEqual(q_reference["ideal_rank_scaled_elapsed_s"], 22816 * 4)

                for model, job in (("l", "6011"), ("q", "6012")):
                    arm = late["models"][model]
                    run = runs / f"g451_l12_z39_{model}_{job}"
                    summary = dict(model=model, aexp=EPOCHS["z39"],
                                   step=arm["start_step"] + arm["estimated_steps"], checkpoint_bytes=680)
                    checkpoint(run, summary, (base / f"{model}.nml").read_text(), 5)
                    (run / "policy.json").write_text(json.dumps(arm))
                    account(job, arm["ranks"], 30000)
                account("1910324", 64, 36000)
                with patch("g451_l13_restart.check_snapshot",
                           return_value={"max_particles_per_rank": 0}):
                    # A post-comparison restart can reuse z39 even when z29 was never made.
                    direct = fixed_epoch(base, "2000", "6011", "6012", table, base,
                                         initial_level=12, destination="z7", origin="z39")
                    self.assertTrue(direct["ready"])
                    self.assertEqual(direct["output_label"], "z7-part")
                    aout = direct["models"]["q"]["scheduled_aout"]
                    self.assertTrue(at_epoch("z7-part", aout, initial_level=12, origin="z39"))
                    early = (EPOCHS["z39"] + EPOCHS["z29"]) / 2
                    self.assertTrue(at_epoch("z7-part", early, initial_level=12, origin="z39"))
                    self.assertFalse(at_epoch("z7-part", early, initial_level=12))
                    for model, job in (("l", "10011"), ("q", "10012")):
                        arm = direct["models"][model]
                        self.assertEqual(arm["l12_origin"], "z39")
                        self.assertEqual(arm["parent_marker"], f"G451_L12_Z39_VERIFIED {model}")
                        self.assertEqual((arm["input_number"], arm["output_number"]), (5, 6))
                        self.assertEqual((arm["dumps"], arm["backups"]), (1, 0))
                        run = runs / f"g451_l12_z7-part_{model}_{job}"
                        saved = dict(model=model, aexp=aout,
                                     step=arm["start_step"] + arm["estimated_steps"], checkpoint_bytes=685)
                        checkpoint(run, saved, (base / f"{model}.nml").read_text(), 6)
                        (run / "policy.json").write_text(json.dumps(arm))
                        account(job, arm["ranks"], 30000)
                    continued = fixed_epoch(base, "2000", "10011", "10012", table, base,
                                            initial_level=12, destination="z7-continue", origin="z39")
                    self.assertTrue(continued["ready"])
                    self.assertEqual(continued["models"]["q"]["l12_origin"], "z39")
                    self.assertEqual(continued["models"]["q"]["parent_marker"], "G451_L12_Z7-PART_VERIFIED q")
                    with self.assertRaisesRegex(ValueError, "changed its L12 source epoch"):
                        fixed_epoch(base, "2000", "10011", "10012", table, base,
                                    initial_level=12, destination="z7-continue", origin="z29")

                    z29 = fixed_epoch(base, "2000", "6011", "6012", table, base,
                                      initial_level=12, destination="z29")
                    self.assertTrue(z29["ready"])
                    self.assertEqual(z29["output_label"], "z29-part")
                    midpoint = z29["models"]["q"]["scheduled_aout"]
                    self.assertLess(EPOCHS["z39"], midpoint)
                    self.assertLess(midpoint, EPOCHS["z29"])
                    for model, job in (("l", "7011"), ("q", "7012")):
                        arm = z29["models"][model]
                        self.assertEqual(arm["scheduled_aout"], midpoint)
                        self.assertEqual(arm["hydro_transport"], ["'llf'", "9"])
                        self.assertEqual(arm["sink_capacity"], 2000)
                        self.assertEqual((arm["dumps"], arm["backups"]), (1, 0))
                        if model == "q":
                            self.assertGreaterEqual(arm["nparttot"], arm["ranks"] * 2**20)
                        run = runs / f"g451_l12_z29-part_{model}_{job}"
                        summary = dict(model=model, aexp=midpoint,
                                       step=arm["start_step"] + arm["estimated_steps"], checkpoint_bytes=685)
                        checkpoint(run, summary, (base / f"{model}.nml").read_text(), 6)
                        (run / "policy.json").write_text(json.dumps(arm))
                        account(job, arm["ranks"], 30000)
                    tail = fixed_epoch(base, "2000", "7011", "7012", table, base,
                                       initial_level=12, destination="z29-continue")
                    self.assertTrue(tail["ready"])
                    self.assertEqual(tail["output_label"], "z29")
                    for model, arm in tail["models"].items():
                        self.assertEqual(arm["scheduled_aout"], EPOCHS["z29"])
                        self.assertEqual((arm["input_number"], arm["output_number"]), (6, 7))
                        self.assertEqual(arm["parent_marker"], f"G451_L12_Z29-PART_VERIFIED {model}")

                    for model, job in (("l", "8011"), ("q", "8012")):
                        arm = tail["models"][model]
                        run = runs / f"g451_l12_z29_{model}_{job}"
                        summary = dict(model=model, aexp=EPOCHS["z29"],
                                       step=arm["start_step"] + arm["estimated_steps"], checkpoint_bytes=690)
                        checkpoint(run, summary, (base / f"{model}.nml").read_text(), 7)
                        (run / "policy.json").write_text(json.dumps(arm))
                        account(job, arm["ranks"], 30000)
                    selected = fixed_epoch(base, "2000", "8011", "8012", table, base,
                                           initial_level=12, destination="z7")
                    self.assertTrue(selected["ready"])
                    self.assertEqual(selected["output_label"], "z7-part")
                    split_a = selected["models"]["q"]["scheduled_aout"]
                    self.assertLess(split_a, EPOCHS["z9"])
                    self.assertTrue(at_epoch("z7-part", split_a, initial_level=12))
                    self.assertFalse(at_epoch("z7-part", split_a, initial_level=13))
                    for model, job in (("l", "9011"), ("q", "9012")):
                        arm = selected["models"][model]
                        run = runs / f"g451_l12_z7-part_{model}_{job}"
                        self.assertEqual(arm["scheduled_aout"], split_a)
                        self.assertEqual(arm["parent_marker"], f"G451_L12_Z29_VERIFIED {model}")
                        self.assertEqual((arm["dumps"], arm["backups"]), (1, 0))
                        self.assertEqual((arm["input_number"], arm["output_number"]), (7, 8))
                        summary = dict(model=model, aexp=split_a,
                                       step=arm["start_step"] + arm["estimated_steps"], checkpoint_bytes=690)
                        checkpoint(run, summary, (base / f"{model}.nml").read_text(), 8)
                        (run / "policy.json").write_text(json.dumps(arm))
                        account(job, arm["ranks"], 30000)
                    resumed = fixed_epoch(base, "2000", "9011", "9012", table, base,
                                          initial_level=12, destination="z7-continue")
                    self.assertTrue(resumed["ready"])
                    self.assertGreater(resumed["models"]["q"]["scheduled_aout"], split_a)
                    self.assertEqual(resumed["models"]["q"]["parent_marker"], "G451_L12_Z7-PART_VERIFIED q")
                    self.assertEqual(resumed["models"]["q"]["input_number"], 8)


    def test_writer_checks_the_l13_refinement_mass(self):
        ranks = 32
        prefix = np.array([1., 2., 3.], dtype="<f8")
        suffix = [16., 1., ranks, 8, 20, 1, 18, 20, .5, .5, MASS_CUT_L13,
                  1, .15, 1., 0, 1, 1, 1, 1, 1]
        with TemporaryDirectory() as folder, ExitStack() as stack:
            stack.enter_context(patch.object(g451_writer, "TABLE", len(prefix)))
            stack.enter_context(patch.object(g451_writer, "RANK", len(prefix) + 2))
            stack.enter_context(patch.object(g451_writer, "TABLE_SHA", hashlib.sha256(prefix).hexdigest()))
            with h5py.File(Path(folder) / "output.h5", "w") as handle:
                header = handle.create_group("header")
                header.attrs.update(ncpu=ranks, nstep_coarse=392)
                particles = handle.create_group("particles")
                particles.attrs.update(stellar_source_model_enabled=1, npart_total=0)
                particles["stellar_source_model_values"] = np.r_[prefix, suffix]
                for field in ("bound_key", "bound_key_middle", "bound_key_low"):
                    handle["domain/" + field] = np.zeros(ranks + 1)
                handle.create_group("amr")
                result = g451_writer.check(handle, "l", ranks, mass_cut_refine=MASS_CUT_L13)
                self.assertEqual(result["writer"], ranks)
                self.assertEqual(result["step"], 392)
                with self.assertRaises(AssertionError):
                    g451_writer.check(handle, "l", ranks)


if __name__ == "__main__":
    unittest.main()
