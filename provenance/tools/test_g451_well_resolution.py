"""Synthetic ambiguity, coverage and checkpoint tests for the two-resolution search."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from g451_l13_history import EPOCHS
from g451_well_resolution import SLOTS, WRITERS, compare, digest, match, persistence, verify


def sample(key, points, phase="epoch"):
    a = EPOCHS[phase]
    return dict(meta=dict(aexp=a, model=key[0], synchronized=key[0] == "q", box_kpc=a*30000.,
                          h0=67.36, omega_m=.3, omega_l=.7, omega_k=0.),
                peaks=[dict(cell_xyz=[x, 1, 1], status="candidate", on_common_footprint=True,
                            radii=[dict(bulk_peculiar_kms=[0., 0., 0.])]) for x in points])


def result(phase, missing=False, sites=None):
    records = {key: sample(key, [i+1] if sites is None else sites[key], phase) for i, key in enumerate(SLOTS)}
    trace = np.ones((16, 3, 3), bool)
    common = trace.copy()
    common[4, 1, 1] = not missing
    return compare(phase, records, np.zeros(3, int), common, trace)


class TestWells(unittest.TestCase):
    def test_two_epochs(self):
        first, second = result("epoch"), result("z71")
        self.assertEqual(len(first["four_way_sites"]), 1)
        history = persistence(first, second)
        self.assertEqual(len(history["q"]["synchronized_candidates"]), 1)
        self.assertEqual(len(history["l"]["matched_sites"]), 1)
        self.assertEqual(history["l"]["synchronized_candidates"], [])
        json.dumps(history, allow_nan=False)
        with self.assertRaises(ValueError):
            persistence(second, first)

    def test_partial_coverage(self):
        first = result("epoch", missing=True)
        self.assertEqual(first["coverage"], "partial")
        self.assertEqual(first["four_way_sites"], [])
        self.assertEqual(first["samples"]["q13"]["common_counts"]["peaks"], 0)
        self.assertEqual(persistence(first, result("z71"))["q"]["matched_sites"], [])

    def test_ambiguity_before_clipping(self):
        left, right = sample("q12", [4]), sample("q13", [1, 7])
        right["peaks"][1]["on_common_footprint"] = False
        self.assertFalse(match(left, right)["common_pairs"])

    def test_broken_square(self):
        a = result("epoch", sites=dict(l12=[], l13=[], q12=[1], q13=[4]))
        b = result("z71", sites=dict(l12=[], l13=[], q12=[1], q13=[7]))
        series = persistence(a, b)["q"]
        self.assertTrue(all(series[k]["eligible_for_persistence"] for k in ("l12", "l13")))
        self.assertFalse(series["synchronized_candidates"])

    def test_wrong_assignment(self):
        rows = {key: sample(key, []) for key in SLOTS}
        rows["l12"]["meta"]["aexp"] = .01
        trace = np.ones((4, 3, 3), bool)
        with self.assertRaises(ValueError):
            compare("epoch", rows, np.zeros(3, int), trace, trace)

    def test_sealed_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            run = base / "runs" / ("g451_l12_epoch_l_" + str(WRITERS["l12"]))
            data = run / "output_00001/data_00001.h5"
            data.parent.mkdir(parents=True)
            (run/"COMPLETE").write_text("G451_L12_EPOCH_VERIFIED l\n")
            manifest = {}
            for group, files in (("artifacts", ("effective.nml", "summary.json")),
                                 ("checkpoint", ("output_00001/info_00001.txt", "output_00001/data_00001.h5"))):
                for name in files:
                    (run/name).write_bytes(b"fixture")
                f = run/(group+".sha256")
                f.write_text("".join(f"{digest(run/name)}  {name}\n" for name in files))
                manifest[f.name] = digest(f)
            report = dict(models=dict(l=dict(snapshots=[str(data)], manifest_digests=[manifest])))
            self.assertEqual(verify(base, "epoch", "l12", report), data)
            (run/"checkpoint.sha256").write_text("")
            with self.assertRaisesRegex(ValueError, "Manifest changed"):
                verify(base, "epoch", "l12", report)

    def test_restart_namelist_in_nested_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            run = base/"runs"/"g451_l13_z71_q_123"
            data = run/"output_00002/data_00002.h5"
            data.parent.mkdir(parents=True)
            (run/"COMPLETE").write_text("G451_L13_Z71_VERIFIED q\n")
            parent = base/"runs"/f"g451_l13_epoch_q_{WRITERS['q13']}"
            (run/"policy.json").write_text(json.dumps(dict(output_number=2, parent_job=WRITERS["q13"],
                                                           parent=str(parent))))
            for name in ["effective.nml", "summary.json", "output_00002/data_00002.h5", "output_00002/info_00002.txt"]:
                (run/name).write_bytes(b"fixture")
            manifest = {}
            for group, names in (("inputs", ["effective.nml"]),
                                 ("artifacts", ["inputs.sha256", "policy.json", "summary.json"]),
                                 ("checkpoint", ["output_00002/data_00002.h5", "output_00002/info_00002.txt"])):
                f = run/(group+".sha256")
                f.write_text("".join(f"{digest(run/name)}  {name}\n" for name in names))
                manifest[f.name] = digest(f)
            row = dict(snapshots=[None, str(data)], manifest_digests=[None, manifest])
            report = dict(models=dict(q=row))
            self.assertEqual(verify(base, "z71", "q13", report), data)
            (run/"effective.nml").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "restart namelist"):
                verify(base, "z71", "q13", report)
