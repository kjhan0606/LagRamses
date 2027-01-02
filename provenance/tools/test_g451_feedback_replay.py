"""Exercise replay with small particle records and real RAMSES audit routines."""
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py

from g451_feedback_replay import expansion_interval, replay
from g451_population import particle_inventory, stellar_budget, transition
from test_g451_birth_clock import output


def manifest(folder, name, keys):
    (folder / name).write_text("".join(
        f"{hashlib.sha256((folder / key).read_bytes()).hexdigest()}  {key}\n" for key in keys))


class FeedbackReplay(unittest.TestCase):
    def prepare(self, level="", model="q", empty=False):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.parent, self.child = [self.base / "runs" / f"g451_{level}{epoch}_{model}_{job}"
                                   for epoch, job in (("z9", 101), ("z7", 102))]
        self.level = level
        dm = int(model == "l")
        sph = 8.**(-13 if level == "l13_" else -12)
        quantum = .1*sph
        for n, (run, label, a) in enumerate(((self.parent, "Z9", .1), (self.child, "Z7", .125)), 1):
            run.mkdir(parents=True)
            (run / "COMPLETE").write_text(f"G451_{level.upper()}{label}_VERIFIED {model}")
            ids, times = ([19], [-1.5]) if n == 1 else ([25, 19, 22], [-1., -1.5, -1.25])
            if empty:
                ids, times = [], []
            path = output(run, n, ids + [50]*dm, times + [0.]*dm)
            if n == 1:
                t = a*a * 365.25 * 86400 * 1.e6
                path.with_name("info_00001.txt").write_text(
                    f"aexp={a}\nH0=70\nomega_m=.05\nunit_t={t}\nunit_l={t*1.e7/a}\nunit_d=1.e-28\n")
            with h5py.File(path, "r+") as f:
                f["header"].attrs["aexp"] = a
                f["header"].attrs.update(mass_sph=sph, omega_b=.05, nlevelmax=20, boxlen=1.)
                f["particles/mass"][:] = quantum
                f["particles/mp0"][:] = quantum
                f["header"].attrs.update(omega_l=.95, omega_k=0., qumond_force_enabled=int(model == "q"))
                if model == "q":
                    f["header"].attrs["qumond_proper_time"] = -1.3 if n == 1 else -.2
                if dm:
                    p = f["particles"]
                    p.attrs["nstar_tot"] = len(ids)
                    p["ptypep"][-1] = 0
                    p["birth_epoch"][-1] = 0.
                    header = path.with_name(f"header_{n:05d}.txt")
                    data = header.read_text().splitlines()
                    data[3], data[5] = "1", str(len(ids))
                    header.write_text("\n".join(data)+"\n")
                if not empty:
                    f["particles/indtab"][:len(ids)] = .1*n
                summary = dict(model=model, aexp=a, step=n*4, **particle_inventory(f))
            (run / "summary.json").write_text(json.dumps(summary))
            policy = dict(output_number=n, model=model, reader_ranks=2, writer_ranks=2)
            if level:
                policy = dict(output_number=n, ranks=2, expected_cdm=dm, sink_capacity=8)
            if n == 2:
                policy.update(start_step=4, start_aexp=.1, scheduled_aout=.125, input_number=1)
                if level:
                    policy.update(parent=str(self.parent), parent_job=101,
                                  parent_marker=(self.parent / "COMPLETE").read_text())
                if level == "l12_":
                    policy["l12_origin"] = "z9"
            (run / "policy.json").write_text(json.dumps(policy))
        self.first = self.parent / "output_00001/data_00001.h5"
        self.last = self.child / "output_00002/data_00002.h5"
        (self.child / "effective.nml").write_text(
            "rar_birth_level=20\nlevelmax=20\nm_star=.1\nf_w=0.\nboxlen=1.\n")
        volume = 8.**-20
        d = quantum/volume
        for rank, star, when in [(0, 25, "-1.0"), (1, 22, "-1.25D+00")]:
            (self.child / f"rank_{rank}.log").write_text("" if empty else
                f"RAR_STELLAR_BIRTH_V1 5 20 3 {star} {when} {volume} {quantum} {4*d} {3*d} 0 0 0 0\n")
        audit = transition(self.first, self.last, dm, 2, self.child)
        for side in ("before", "after"):
            for k in ("feedback_age_sha256", "proper_birth_sha256", "proper_birth_range_code"):
                audit[side].pop(k, None)
        for k in ("advanced_old_stars", "advanced_new_stars"):
            del audit[k]
        if level:
            audit = dict(population=audit, stellar_mass=stellar_budget(self.last, audit))
        (self.child / "population.json").write_text(json.dumps(audit))
        self.sign()

    def sign(self, wrong=False):
        for n, run in enumerate((self.parent, self.child), 1):
            keys = ["summary.json", "policy.json", "checkpoint.sha256"]
            prefix = f"output_{n:05d}/"
            checkpoint = [prefix+k for k in ("COMPLETE", f"data_{n:05d}.h5", f"info_{n:05d}.txt")]
            if self.level:
                checkpoint.append(prefix + f"header_{n:05d}.txt")
            manifest(run, "checkpoint.sha256", checkpoint)
            if n == 2:
                if not self.level:
                    keys.append(prefix + "header_00002.txt")
                keys.extend(["inputs.sha256", "population.json", "logs.sha256"])
                manifest(run, "logs.sha256", ["rank_0.log", "rank_1.log"])
                manifest(run, "inputs.sha256", ["effective.nml", (run if wrong else self.parent) / "checkpoint.sha256",
                         self.parent / "artifacts.sha256", self.first.with_name("header_00001.txt")])
            manifest(run, "artifacts.sha256", keys)

    def check(self):
        return replay(self.base, self.parent.name, self.child.name)

    def test_upgrades_legacy_and_resolution_receipts(self):
        for level, model in (("", "q"), ("l12_", "q"), ("l13_", "l")):
            with self.subTest(level=level, model=model):
                self.prepare(level, model)
                report = self.check()
                self.assertEqual(report["status"], "stellar_clocks_checked")
                self.assertEqual(report["stellar_donors"]["fraction_of_birth_mass_below_floor"],
                                 1. if level == "l13_" else 0.)
                self.assertEqual(report["headers_without_archived_digest"], [])
                self.assertEqual(report["population"]["advanced_old_stars"], 1)
                self.assertEqual(report["population"]["advanced_new_stars"], 2)
                self.assertAlmostEqual(report["stellar_mass"]["active_star_birth_span_myr"], .5)

                self.assertAlmostEqual(report["feedback"]["processed_age_range_myr"][1], .2)
                if model == "q":
                    self.assertAlmostEqual(report["feedback"]["maximum_unprocessed_age_myr"], 1.1)
                else:
                    self.assertNotIn("stellar_age_range_myr", report["feedback"])

    def test_original_zoom_authenticates_capture_evidence(self):
        self.prepare()
        ledger = self.child / "smbh_capture_ledger_v1.jsonl"
        ledger.write_text("unverified")
        with self.assertRaisesRegex(ValueError, "unverified capture ledger"):
            self.check()
        ledger.unlink()
        saved = self.child / "population.json"
        record = json.loads(saved.read_text())
        record["sink_captures"] = dict(ledger_sha256=None, events=[], new_sink_ids=[])
        saved.write_text(json.dumps(record))
        self.sign()
        self.assertEqual(self.check()["population"]["sink_captures"], record["sink_captures"])
        record["sink_captures"]["events"].append({"survivor": 2})
        saved.write_text(json.dumps(record))
        self.sign()
        with self.assertRaisesRegex(ValueError, "changed sink capture history"):
            self.check()

    def test_expansion_interval(self):
        value = expansion_interval(.025, 1/30, (1., 0., 0., 67.36))
        self.assertAlmostEqual(value, 2/3*((1/30)**1.5-.025**1.5), places=16)

    def test_wrong_l12_source(self):
        self.prepare("l12_")
        record = self.child / "policy.json"
        record.write_text(json.dumps(dict(json.loads(record.read_text()), l12_origin="z29")))
        self.sign()
        with self.assertRaisesRegex(ValueError, "unexpected resolution restart"):
            self.check()

    def test_invalid_proper_clock_without_stars(self):
        self.prepare(empty=True)
        with h5py.File(self.last, "r+") as f:
            f["header"].attrs["qumond_proper_time"] = -1.3
        self.sign()
        with self.assertRaisesRegex(ValueError, "non-increasing proper clock"):
            self.check()

    def test_empty_catalogue(self):
        self.prepare(empty=True)
        self.assertEqual(self.check()["status"], "no_stars")

    def test_rehashed_regression_hidden_from_legacy_star_digest(self):
        self.prepare()
        with h5py.File(self.last, "r+") as f:
            f["particles/indtab"][1] = .01
        with self.assertRaisesRegex(ValueError, "checksum mismatch"):
            self.check()
        self.sign()
        with self.assertRaisesRegex(ValueError, "age regressed"):
            self.check()

    def test_wrong_parent_and_changed_log(self):
        self.prepare()
        self.sign(wrong=True)
        with self.assertRaisesRegex(ValueError, "different parent"):
            self.check()
        self.sign()
        (self.child / "rank_1.log").write_text("")
        with self.assertRaisesRegex(ValueError, "checksum mismatch"):
            self.check()

    def test_conflicting_birth_count(self):
        self.prepare()
        record = self.child / "population.json"
        record.write_text(json.dumps(dict(json.loads(record.read_text()), new_stars=4)))
        self.sign()
        with self.assertRaisesRegex(ValueError, "changed measurement population.new_stars"):
            self.check()
