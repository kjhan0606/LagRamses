"""Locate gas cells that lose positive thermal energy during a native AMR remap."""
import argparse
import json
from pathlib import Path

import numpy as np


def read(run, phase):
    cells = {}
    for rank in (1, 2):
        path = run / f"gas_regrid_00000_{phase}_rank{rank:05}.tsv"
        with path.open() as source:
            tag, step, t, a, box, fields = source.readline()[1:].split()
            if tag != "remap" or int(step) != 0 or int(fields) != 19 or abs(float(a)-.020003) > 1e-13:
                raise ValueError(f"Unexpected remap header in {path}")
            for row in np.loadtxt(source, ndmin=2):
                key = tuple(map(int, row[:4]))
                if key in cells or len(row) != 23 or row[4] <= 0 or not np.isfinite(row).all():
                    raise ValueError(f"Invalid or duplicated AMR leaf {key}")
                cells[key] = row[4:], rank
    if sum(2.**(-3*k[0]) for k in cells) != 1:
        raise ValueError("Incomplete leaf volume")
    return cells


def internal(state):
    return float(state[4] - .5 * np.sum(state[1:4]**2) / state[0])


def cell(key, leaves):
    u, rank = leaves[key]
    return dict(level_ijk=key, mpi_rank_zero_based=rank-1, density=u[0],
                momentum=u[1:4].tolist(), total_energy=u[4], internal_energy=internal(u))


def analyze(run):
    before, after = (read(run, phase) for phase in ("before", "after"))
    bad = sorted((k for k,(u,_) in after.items() if internal(u) <= 0),
                 key=lambda k: (internal(after[k][0]), k))
    sample = None
    if bad:
        key = bad[0]
        sample = dict(child=cell(key, after))
        parent = (key[0]-1, *(i//2 for i in key[1:]))
        if parent in before:
            sample["parent"] = cell(parent, before)
            siblings = [(key[0], *(2*j+b for j,b in zip(parent[1:],bits))) for bits in np.ndindex(2,2,2)]
            if all(k in after for k in siblings):
                sample["sibling_internal_energies"] = [internal(after[k][0]) for k in siblings]
                avg = np.mean([after[k][0][:5] for k in siblings], axis=0)
                sample["siblings_mean_minus_parent_conserved"] = (avg-before[parent][0][:5]).tolist()
    def totals(leaves):
        return np.sum([v[0]*2.**(-3*k[0]) for k,v in leaves.items()],axis=0)
    delta = (totals(after)-totals(before))[:5]
    return dict(before_leaves=len(before), after_leaves=len(after),
                before_min_internal=min(internal(v[0]) for v in before.values()),
                after_min_internal=min(internal(v[0]) for v in after.values()),
                nonpositive_before=sum(internal(v[0]) <= 0 for v in before.values()),
                nonpositive_after=len(bad), nonpositive_new_leaves=sum(k not in before for k in bad),
                conserved_box_change=delta.tolist(), worst=sample), before


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    args=parser.parse_args()
    result={}
    before={}
    for mode in ("dense","injection"):
        result[mode],before[mode]=analyze(args.run/mode/"run")
    if before["dense"].keys()!=before["injection"].keys():
        raise ValueError("The two pre-remap leaf geometries differ")
    result["pre_remap_max_abs_delta_rho_momentum_energy"]=np.max([
        np.abs(before["dense"][k][0][:5]-before["injection"][k][0][:5]) for k in before["dense"]],axis=0).tolist()
    print(json.dumps(result,indent=2,allow_nan=False))
