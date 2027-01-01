"""Exercise both native RAR readers through adjacent mock G451 archives."""
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np

from g451_stellar_sequence import histories, main, validate_restart
from g451_rar_epoch import paired_epoch
from test_g451_rar import fixture


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def manifest(p, entries, root=None):
    p.write_text("".join(f"{digest(f)}  {f.relative_to(root) if root else f}\n" for f in entries))


def stage(base, z, job, parent=None):
    a = 1./(1.+z)
    stage_name = f"z{z}"
    paths, receipts = {}, []
    for m, writer in (("l", job+10), ("q", job+20)):
        run = base/"runs"/f"g451_{stage_name}_{m}_{writer}"
        number = "00012" if z else "00013"
        path = run/("output_"+number)/f"data_{number}.h5"
        path.parent.mkdir(parents=True)
        fixture(path, m == "q")
        with h5py.File(path, "r+") as f:
            h = f["header"].attrs
            h.modify("aexp", a)
            h.modify("boxlen_ini", h["boxlen_ini"]/a)
            p = f["particles"]
            p["mp0"] = p["mass"][:]
            for key in ("birth_epoch", "tpp"):
                p[key] = np.full(len(p["mass"]), -.5)
            gas = f["hydro/level_5"]
            gas["uold_19" if m=="q" else "uold_18"] = .8*gas["uold_1"][:]
            om = float(h["omega_m"])
        # Match the mass and velocity scales in the cosmological fixture.
        info = path.with_name(f"info_{number}.txt")
        unit_l = 32*3.0856775814913673e21
        info.write_text(f"aexp={a}\nH0=70\nomega_m={om}\nunit_l={unit_l}\nunit_d=1.e-26\n"
                        f"unit_t={unit_l/(1.e7*.0007*32/a**2)}\n")
        (run/"COMPLETE").write_text("G451_"+stage_name.upper()+"_VERIFIED "+m)
        (run/"summary.json").write_text(json.dumps(dict(model=m, aexp=a, active_stars=4)))
        manifest(run/"checkpoint.sha256", [path, info], run)
        previous = None if parent is None else parent[m].parents[1]
        manifest(run/"inputs.sha256", [] if previous is None else [previous/"checkpoint.sha256",
                                                                 previous/"artifacts.sha256"])
        manifest(run/"artifacts.sha256", [run/"checkpoint.sha256", run/"summary.json", run/"inputs.sha256"], run)
        receipts.extend(run/name for name in ("checkpoint.sha256", "summary.json", "artifacts.sha256", "COMPLETE"))
        paths[m] = path
    state = dict(stage=stage_name, models={m:dict(aexp=a, active_stars=4) for m in "lq"})
    pair = paired_epoch(paths, state, radii=(2.4, 3.4, 4.4), size=16)
    folder = base/"analysis"/f"g451_rar_epoch_{job}"
    folder.mkdir(parents=True)
    (folder/"COMPLETE").write_text(f"G451_RAR_EPOCH_VERIFIED {stage_name}")
    manifest(folder/"parents.sha256", receipts)
    (folder/"pair.json").write_text(json.dumps(pair))
    (folder/"snapshots.txt").write_text(f"{stage_name} {paths['l']} {paths['q']}\n")
    manifest(folder/"artifacts.sha256", [folder/n for n in ("parents.sha256", "pair.json", "snapshots.txt")], folder)
    return paths


class SequenceTest(unittest.TestCase):
    def test_sequence(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            parent = stage(base, 1, 101)
            end = stage(base, 0, 102, parent)
            result = main(base, "101", "102")
            for model in "lq":
                branch = result["models"][model]
                self.assertEqual(branch["membership"]["status"], "reciprocal")
                self.assertEqual(branch["membership"]["shared_stars"], 4)
                self.assertEqual(branch["common_proper_kpc"], [(2.4, 3.4), (3.4, 4.4)])
            with end["l"].open("ab") as stream:
                stream.write(b"changed")
            with self.assertRaisesRegex(ValueError, "bad checkpoint"):
                main(base, "101", "102")

    def test_unrelated(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            stage(base, 1, 103)
            stage(base, 0, 104)
            evidence = {}
            first, last = [histories(base, job, evidence) for job in ("103", "104")]
            with self.assertRaisesRegex(ValueError, "parent"):
                validate_restart(first, last, evidence)


if __name__ == "__main__":
    unittest.main()
