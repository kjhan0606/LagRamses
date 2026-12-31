"""Check the first L13 restart's clocks, allocation, and writer identity."""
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
from g451_l13_restart import L12, L12_NEXT, L13, cost, plan, restart_deck, setting


A0 = 0.011699877790578905
A1 = 0.01387312356273937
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
        for original, invalid in (("noutput=1", "noutput=2"), ("rt=.false.", "rt=.true."),
                                  ("foutput=1000000000", "foutput=10")):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                restart_deck(LCDM.replace(original, invalid), "l", previous, A1, 1000)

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
            with (patch("g451_l13_restart.check_snapshot", return_value={"step": 350}),
                  patch("g451_l13_restart.shutil.disk_usage",
                        return_value=type("Space", (), {"free": 20 * 1024**3})())):
                result = plan(root, "2000", "2001", "2002", table, root)
                self.assertTrue(result["ready"])
                for model in jobs:
                    arm = result["models"][model]
                    self.assertEqual(arm["scheduled_aout"], A1)
                    self.assertEqual(arm["dumps"], 1)
                    self.assertEqual(arm["backups"], 0)
                    self.assertEqual(float(setting((root / f"{model}.nml").read_text(), "aout")), A1)
                q_deck = root / "runs/g451_l13_epoch_q_2002/effective.nml"
                q_deck.write_text(q_deck.read_text().replace("slope_type=1", "slope_type=9"))
                with self.assertRaisesRegex(ValueError, "mismatched epochs or hydro transport"):
                    plan(root, "2000", "2001", "2002", table, root)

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
