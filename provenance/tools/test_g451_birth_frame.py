"""Sensitivities of the stellar frame on periodic and native synthetic data."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np

from g451_birth_frame import restricted_frame, rotation
from zoom_stellar_groups import groups, measure


def records(ids, remove):
    births = {i: (2, .3, float(i), 1, 7 if i in remove else 9, i in remove) for i in ids}
    stars = np.array([(i, .3, float(i)) for i in sorted(ids)],
                     dtype=[("id", "i8"), ("proper", "f8"), ("initial", "f8")])
    return births, stars


class Frame(unittest.TestCase):
    def setUp(self):
        # Across the periodic face. The heavier pair rotates about the opposite pole.
        pos = np.array([[.002, .5, .5], [.998, .5, .5], [0., .502, .5], [0., .498, .5]])
        vel = np.array([[0., 1., 0.], [0., -1., 0.], [1., 0., 0.], [-1., 0., 0.]])
        mass, ids = np.array([1., 1., 2., 2.]), np.array([3, 1, 4, 2])
        found = []
        original = groups(pos, mass, ids, 100., 1., 2, vel)
        streamed = groups(pos, mass, ids, 100., 1., 2, vel,
                          visit=lambda *args: found.append(args))
        self.assertEqual(original, streamed)
        self.args, = found

    def frame(self, *remove):
        return restricted_frame(*self.args, 100., *records(self.args[1], remove))

    def test_wrap_and_distinct_weights(self):
        frame = self.frame(3)
        self.assertAlmostEqual(frame["centre_box"][0], .9996)
        self.assertAlmostEqual(frame["centre_shift_kpc"], .04)
        self.assertAlmostEqual(frame["fraction_omitted_now"], 1/6)
        self.assertAlmostEqual(frame["fraction_omitted_at_birth"], .3)
        self.assertAlmostEqual(frame["bulk_shift_kms"], .2)

    def test_oriented_spin(self):
        self.assertEqual(self.frame()["status"], "unchanged")
        self.assertAlmostEqual(self.frame(2, 4)["axis_change_deg"], 180.)
        self.assertEqual(self.frame(2, 3, 4)["status"], "undefined_spin")
        empty = self.frame(1, 2, 3, 4)
        self.assertEqual(empty["status"], "empty")
        self.assertIsNone(rotation(None, empty, {"rings": []}))

    def test_reject_incomplete_or_reused_id(self):
        births, stars = records(self.args[1], ())
        births.pop(1)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            restricted_frame(*self.args, 100., births, stars)
        births, stars = records(self.args[1], ())
        stars["proper"][2] = .4
        with self.assertRaises(AssertionError):
            restricted_frame(*self.args, 100., births, stars)

    def test_history_across_two_restarts(self):
        from hashlib import sha256
        from g451_l13_history import EPOCHS, history
        from g451_birth_frame import collect

        def digest(path, name=None):
            return f"{sha256(path.read_bytes()).hexdigest()}  {name or path}\n"

        def manifest(run, target, files):
            (run/target).write_text("".join(digest(run/f, f) for f in files))

        with TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            mass = .1 * 8.**-13
            volume = 8.**-20
            parents = ""
            for i, label in enumerate(("epoch", "z71", "z49"), start=1):
                run = root/f"g451_l13_{label}_q_{i}"
                run.mkdir()
                (run/"COMPLETE").write_text(f"G451_L13_{label.upper()}_VERIFIED q")
                summary = dict(model="q", step=i, aexp=EPOCHS[label], cumulative_births=i-1)
                (run/"summary.json").write_text(json.dumps(summary))
                artifacts = ["summary.json", "checkpoint.sha256"]
                if i == 3:
                    out = run/"output_00003"
                    out.mkdir()
                    path = out/"data_00003.h5"
                    with h5py.File(path, "w") as f:
                        f.create_group("header").attrs.update(
                            mass_sph=8.**-13, omega_b=.05, omega_m=.05, nlevelmax=20, boxlen=1.)
                    for name in ("COMPLETE", "header_00003.txt", "info_00003.txt"):
                        (out/name).write_text(name)
                    manifest(run, "checkpoint.sha256", ["output_00003/"+f for f in
                             ("COMPLETE", "header_00003.txt", "info_00003.txt", "data_00003.h5")])
                else:
                    (run/"checkpoint.sha256").write_text(digest(run/"summary.json"))
                if i > 1:
                    (run/"effective.nml").write_text(
                        "rar_birth_level=20\nlevelmax=20\nm_star=.1\nf_w=0\nboxlen=1\n")
                    (run/"inputs.sha256").write_text(digest(run/"effective.nml", "effective.nml")
                                                     + digest(last/"checkpoint.sha256"))
                    policy = dict(ranks=1, output_number=i, parent=str(last), parent_job=str(i-1))
                    (run/"policy.json").write_text(json.dumps(policy))
                    before = (14 if i == 2 else 16) * mass/volume
                    log = (f"RAR_STELLAR_BIRTH_V1 {i-1} 20 1 {i} .3 {volume} {mass} "
                           f"{before} {before-mass/volume} 1 1 1 1\n")
                    (run/"rank_0.log").write_text(log)
                    manifest(run, "logs.sha256", ["rank_0.log"])
                    audit = dict(before=previous, after=dict(summary, ranks=1), new_stars=1)
                    saved = dict(population=audit, stellar_mass=dict(code_mass_msun=1., birth_mass_msun=mass))
                    (run/"population.json").write_text(json.dumps(saved))
                    artifacts.extend(["inputs.sha256", "policy.json", "logs.sha256", "population.json"])
                manifest(run, "artifacts.sha256", artifacts)
                parents += digest(run/"artifacts.sha256")
                last, previous = run, dict(summary, ranks=1)
            parents += digest(run/"checkpoint.sha256") + digest(run/"summary.json")
            _, chain = history(root, "z49", "q", "3")
            selected, *_ = collect(path, chain, "q", parents, {2, 3}, {}, {})
            self.assertTrue(selected[2][-1])
            self.assertFalse(selected[3][-1])
            (chain[1][1]/"rank_0.log").write_text("changed")
            with self.assertRaisesRegex(ValueError, "checksum"):
                collect(path, chain, "q", parents, {2, 3}, {}, {})

    def test_resample_native_gas(self):
        from test_g451_rar import fixture
        from g451_rar_epoch import paired_epoch
        with TemporaryDirectory() as temp:
            paths = {m: Path(temp)/(m+".h5") for m in "lq"}
            for m, path in paths.items():
                fixture(path, m=="q")
                with h5py.File(path, "r+") as f:
                    gas = f["hydro/level_5"]
                    gas["uold_19" if m=="q" else "uold_18"] = .8*gas["uold_1"][:]
            state = dict(stage="test", models={m:dict(aexp=1., active_stars=4) for m in paths})
            report = paired_epoch(paths, state, radii=(2.4, 3.4, 4.4), size=16)
            for m, path in paths.items():
                row = report["models"][m]
                members = []
                cat = measure(path, 1., 2, kinematics=True, visit=lambda *args: members.append(args))
                group, ids, *fields = members[0]
                self.assertEqual(group, row["group"])
                def trial(omit):
                    current = restricted_frame(group, ids, *fields, cat["physical_box_kpc"],
                                               *records(ids, omit))
                    result = rotation(path, current, row)
                    json.dumps(result, allow_nan=False)
                    return result
                baseline = trial([])
                self.assertEqual(baseline["restricted"]["samples"][0]["delta_vphi_kms"], 0.)
                # Removing opposite members regenerates the same physical plane.
                same = trial(ids[::2])
                for point in same["restricted"]["samples"]:
                    self.assertAlmostEqual(point["delta_vphi_kms"], 0.)
                    self.assertAlmostEqual(point["delta_g_rot_m_s2"], 0.)
                    self.assertTrue(point["resolved_in_both"])
                shifted = trial(ids[:1])
                self.assertTrue(any(abs(r["delta_vphi_kms"]) > 1.e-9
                                    for r in shifted["restricted"]["samples"]))


if __name__ == "__main__":
    unittest.main()
