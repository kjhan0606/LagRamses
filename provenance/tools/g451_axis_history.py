"""Follow expansion and contraction at common comoving sites in G451."""
from pathlib import Path
import json
import numpy as np

from g451_deformation import manufactured
from g451_strain import STEPS, neighbor_map, principal, read, restrict, usable

AXIS, VOLUME, THREE = 1, 2, 4
FLAGS = dict(any_axis=AXIS, shrinking_volume=VOLUME, all_axes=THREE)


def classify(rates, trace):
    if (rates.shape != (len(trace), 3) or not len(rates)
            or not np.isfinite(rates).all() or not np.isfinite(trace).all()
            or (np.diff(rates, axis=1) < 0).any()):
        raise ValueError("incomplete or unordered principal rates")
    np.testing.assert_allclose(rates.sum(axis=1), trace, rtol=1.e-10, atol=1.e-11)
    axes = (rates < 0).sum(axis=1)
    bits = ((axes > 0)*AXIS | (trace < 0)*VOLUME | (axes == 3)*THREE).astype(np.uint8)
    report = dict(counts=np.bincount(axes, minlength=4).tolist(), min_rates=rates.min(axis=0).tolist(),
                  min_trace=float(trace.min()), volume_contracting=int((trace < 0).sum()),
                  one_or_more_contracting=int((axes > 0).sum()))
    return bits, report


def count(bits):
    return {key:int(np.count_nonzero(bits & flag)) for key, flag in FLAGS.items()}


def coordinates(ids, parents):
    p,z,y,x = np.unravel_index(ids, (len(parents),16,16,16))
    return (16*parents[p]+np.column_stack([x,y,z])).tolist()


def transitions(old, new, parents):
    # Each scale has its own bits. A missing site must never count as a non-detection.
    if old.shape != new.shape or old.shape != (len(parents)*4096, 3):
        raise ValueError("different spatial grids")
    for flags in (old,new):
        if not np.array_equal((flags == 255).any(axis=1), (flags == 255).all(axis=1)):
            raise ValueError("incomplete stencils")
    mask = (old[:,0] != 255) & (new[:,0] != 255)
    if not mask.any():
        raise ValueError("no common cells")
    left, right = old[mask], new[mask]
    full_l = np.bitwise_and.reduce(left, axis=1)
    full_r = np.bitwise_and.reduce(right, axis=1)
    selected = np.flatnonzero((old[:,0] != 255) & ((old[:,0] & AXIS) != 0))
    available = selected[mask[selected]]
    revived = new[available]
    details = [dict(xyz=site, z39=old[i].tolist(), z29=new[i].tolist() if mask[i] else None)
               for i, site in zip(selected,coordinates(selected,parents))]
    return dict(common=int(mask.sum()),
                all_offsets_z39=count(full_l), all_offsets_z29=count(full_r),
                all_offsets_both_epochs=count(full_l & full_r),
                by_offset={str(k):dict(z39=count(left[:,i]),z29=count(right[:,i]),
                                      both_epochs=count(left[:,i] & right[:,i])) for i,k in enumerate(STEPS)},
                selected_by_one_cell_z39=dict(total=len(selected), still_covered=len(available),
                    lost_coverage=len(selected)-len(available),
                    z29_by_offset={str(k):count(revived[:,i]) for i,k in enumerate(STEPS)},
                    z29_all_offsets=count(np.bitwise_and.reduce(revived,axis=1)), sites=details))


def measure(stage, sources, parents, lookup, near, reference):
    fields, meta = {}, {}
    if set(sources) != {"l","q"} or stage not in ("z39","z29"):
        raise ValueError("incomplete pair")
    for model, path in sources.items():
        row = restrict(path, model, lookup, len(parents))
        np.testing.assert_allclose(row['a'], 1/(1+int(stage[1:])), rtol=1.e-11, atol=0)
        state = read(path.parents[1]/"summary.json")
        meta[model] = {k:v for k,v in row.items() if k!="gas"}
        meta[model].update({k:state[k] for k in ("active_stars","sinks","step")})
        fields[model] = row["gas"]
    valid = np.logical_and.reduce([usable(x[0], near) for x in fields.values()])
    n = int(valid.sum())
    if n == 0 or (stage == "z39" and n != reference["centres"]):
        raise ValueError("unexpected coverage")
    output, codes = {}, {}
    for name, data in fields.items():
        codes[name] = np.full((valid.size, 3),255,dtype=np.uint8)
        for i,step in enumerate(STEPS):
            rates, conv = principal(data[1:], near, step, meta[name]["h"]*meta[name]["dx"], valid)
            bits, row = classify(rates, 3.-conv)
            del rates, conv
            if stage == "z39":
                prev = reference["scales"][str(step)][name]
                for key, value in row.items():
                    np.testing.assert_allclose(value,prev[key],rtol=1.e-12,atol=1.e-14)
            output.setdefault(str(step),{})[name] = row
            codes[name][valid.ravel(), i] = bits
            print(stage, name, step, n, count(bits), flush=True)
    return dict(centres=n,models=meta,scales=output), codes


def main():
    if not __debug__:
        raise RuntimeError("checks require assertions")
    manufactured()
    prior = read("matched.json")
    cells = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    parents = np.column_stack([cells[k] for k in ("ix","iy","iz")]).astype(int)
    parents = parents[~np.isin(cells["parent_id"], prior["excluded"])]
    if not len(parents) == prior["common_parents"] == 2014:
        raise ValueError("registration changed")
    lookup, near = neighbor_map(parents)
    reference = read("rates.json")["z39"]
    codes = {}
    output = dict(offsets=list(STEPS), flags=FLAGS,
                  scope="Fixed sites, neither matched parcels nor necessarily the same eigenvectors.")
    for stage in ("z39","z29"):
        specs = Path(stage+".txt").read_text().splitlines()
        if len(specs) != 2:
            raise ValueError("wrong inputs")
        sources = {m:Path(fn) for m,fn in (line.split() for line in specs)}
        output[stage],codes[stage] = measure(stage, sources, parents, lookup, near, reference)
    output["transition"] = {m:transitions(codes["z39"][m],codes["z29"][m],parents) for m in "lq"}
    Path("transitions.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")


if __name__=="__main__":
    main()
