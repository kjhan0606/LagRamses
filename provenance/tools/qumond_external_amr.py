"""Compare QUMOND external-field arithmetic on a fixed partially refined mesh."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from qumond_directional_wave import CASES, OMEGA, store

LEVEL = 5
BINS = ("coarse_far", "coarse_interface", "fine_far", "fine_interface")
CASES_MPI = {
    "strong_reference": ("reference", "strong", 2),
    "strong_test": ("test", "strong", 2),
    "weak_reference": ("reference", "weak", 2),
    "weak_test": ("test", "weak", 2),
    "weak_four": ("test", "weak", 4),
    "zero_reference": ("reference", "zero", 2),
    "zero_test": ("test", "zero", 2),
}


def prepare(root, template):
    nml = template.read_text().replace(" grafic_nreaders=1", " initfile(2)='../ic6'\n grafic_nreaders=1")
    nml = nml.replace(" ivar_refine=0", " ivar_refine=0\n ic_refmap_fixed=.true.\n m_refine=2*1.0d6")
    for label, amplitude in (("strong", 1.e-3), ("weak", 1.e-4), ("zero", 1.e-4)):
        external = np.zeros(3) if label == "zero" else CASES["oblique"]
        source = root / label
        for level in (LEVEL, LEVEL + 1):
            n = 2**level
            folder = source / f"ic{level}"
            folder.mkdir(parents=True)
            x = (np.arange(n) + .5) / n
            values = amplitude * np.sinc(1/n) * np.cos(2*np.pi*x)
            store(folder / "ic_deltab", np.broadcast_to(values, (n,n,n)), OMEGA)
            zero = np.zeros((n,n,n))
            for axis in "xyz":
                store(folder / f"ic_velb{axis}", zero, OMEGA)
            refmap = zero.copy()
            if level == LEVEL:
                refmap[n//4:3*n//4, n//4:3*n//4, n//4:3*n//4] = 1
            store(folder / "ic_refmap", refmap, OMEGA)
        for name, (_, condition, _) in CASES_MPI.items():
            if condition != label:
                continue
            case = source / name
            case.mkdir()
            case.joinpath("effective.nml").write_text(nml.format(
                level=LEVEL, cap=LEVEL + 1, ngrid=2**18, vector=",".join(map(str, external))))


def initial_state(folder, ranks):
    tables = sorted(folder.glob("composite_epoch_00000_rank*_leaf.tsv"))
    if len(tables) != ranks:
        raise ValueError(f"Missing rank publications in {folder}")
    fields = np.concatenate([np.loadtxt(f, usecols=range(1, 13)) for f in tables])
    if not np.isfinite(fields).all():
        raise ValueError(f"Nonfinite initial state in {folder}")
    fields = fields[np.lexsort((fields[:, 3], fields[:, 2], fields[:, 1], fields[:, 0]))]
    log = (folder / "run.log").read_text()
    line = log.split("RAR_QUMOND_PUBLICATION_V1", 1)[1].split()
    if line[0] != "0" or int(line[2]) != len(fields):
        raise ValueError(f"Unexpected publication epoch or count in {folder}")
    return fields, float(line[7])


def regions(fields):
    n = 2**(LEVEL + 1)
    fine = fields[:, 0] == LEVEL + 1
    if set(fields[:, 0]) != {LEVEL, LEVEL + 1}:
        raise ValueError("Expected both occupied levels")
    lower = np.rint(n * (fields[:, 1:4] - fields[:, 4:5]/2)).astype(int)
    fine_level = np.full((n,n,n), -1, dtype=np.int8)
    cell_ids = np.full_like(fine_level, -1, dtype=np.int64)
    for bit in product((0,1), repeat=3):
        keys = lower + np.where(fine[:, None], 0, bit)
        fine_level[tuple(keys.T)] = fine
        cell_ids[tuple(keys.T)] = np.arange(len(fields))
    covered = np.bincount(cell_ids.ravel(), minlength=len(fields))
    np.testing.assert_array_equal(covered, np.where(fine, 1, 8))
    edge = np.logical_or.reduce([fine_level != np.roll(fine_level, sign, axis=axis)
                                 for axis, sign in product(range(3), (-1, 1))])
    touch = np.zeros(len(fields), dtype=bool)
    touch[cell_ids[edge]] = True
    return np.array([~fine & ~touch, ~fine & touch, fine & ~touch, fine & touch])


def compare(reference, tested):
    np.testing.assert_array_equal(reference[:, :5], tested[:, :5])
    np.testing.assert_allclose(reference[:, 5], tested[:, 5], atol=1e-12, rtol=0)
    values = reference[:, 9:12]
    residual = tested[:, 9:12] - values
    outputs = {}
    for name, select in zip(BINS, regions(reference), strict=True):
        vol = reference[select, 4]**3
        if not select.any():
            raise ValueError(f"Empty comparison region {name}")
        rms, error = (float(np.sqrt(np.average(np.sum(f[select]**2, axis=1), weights=vol)))
                      for f in (values, residual))
        if not rms > 0:
            raise ValueError(f"Zero reference RMS in {name}")
        outputs[name] = dict(leaves=int(select.sum()), reference_rms=rms, error_rms=error,
                             relative_force_error=error / rms, volume=float(vol.sum()))
    return outputs


def analyze(root):
    fields, balance, rejected = {}, {}, {}
    for name, (_, label, ranks) in CASES_MPI.items():
        folder = root / label / name
        if (folder / "REJECTED").exists():
            rejected[name] = (folder / "REJECTED").read_text().strip()
            continue
        fields[name], balance[name] = initial_state(folder, ranks)
    result = dict(rejected=rejected, balance=balance, comparisons={})
    pairs = (("strong_reference","strong_test"), ("weak_test","weak_four"),
             ("zero_reference","zero_test"), ("weak_reference","weak_test"))
    for a,b in pairs:
        if a in fields and b in fields:
            result["comparisons"][a+"_versus_"+b] = compare(fields[a], fields[b])
    with root.joinpath("amr_comparison.json").open("x") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")
    if set(rejected) - {"weak_reference"}:
        raise ValueError("A required control or candidate case was rejected")
    for name, records in result["comparisons"].items():
        if max(row["relative_force_error"] for row in records.values()) > 2e-7:
            raise ValueError(f"Force discrepancy exceeds the fixed verification accuracy for {name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "analyze"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--template", type=Path)
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args.root, args.template)
    else:
        analyze(args.root)
