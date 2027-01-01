"""Measure physical gas density changes in identical comoving G451 volumes."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_amr_mass import STRIDE, parents, registration, restrict
from g451_birth_conditions import X, MH, RHOC, fields
from g451_rank_epoch import verify_l32_z39, verify_recovered_q39

WRITERS = {"extend": (3, 1804770, 1804769), "step621": (4, 1804836, 1804835),
           "z39": (5, 1913267, 1910324)}


def average(x):
    """Combine eight adjacent volumes without mixing separate parent cubes."""
    n, side, y, z = x.shape
    if side % 2 or side != y or side != z:
        raise ValueError("Incomplete dyadic cube")
    k = side // 2
    return x.reshape(n, k, 2, k, 2, k, 2).mean(axis=(2, 4, 6))


def changes(before, after, expansion, nbar):
    """before and after are densities divided by the respective cosmic means."""
    if (before.shape != after.shape or not before.size or not 1 < expansion < np.inf
            or not 0 < nbar < np.inf or not np.isfinite(before).all() or not np.isfinite(after).all()
            or np.any(before <= 0) or np.any(after <= 0)):
        raise ValueError("Invalid gas density or expansion")
    ratio = after/before
    proper = ratio/expansion**3
    gain = proper > 1
    total = float(after.sum())
    # Densities near a boundary can change class with rounding. Count these too.
    return dict(sites=before.size, mass_ratio=total/float(before.sum()),
                proper_mean_ratio=total/float(before.sum())/expansion**3,
                mass_gain=int((ratio > 1).sum()), proper_gain=int(gain.sum()),
                near_equal_proper=int((abs(proper-1) <= 1.e-8).sum()),
                final_mass_fraction_proper_gain=float(after[gain].sum())/total,
                peak_proper_ratio=float(proper.max()),
                peak_final_nh_cm3=float(after.max())*nbar,
                peak_fraction_of_sf_density_cut=float(after.max())*nbar/max(1., 200*nbar))


def measure_pair(data, inner, expansion, nbar):
    """Use whole parents with complete L12 coverage in both epochs and models."""
    if (set(data) != {"l0","l1","q0","q1"} or inner.ndim != 1 or inner.dtype != bool
            or any(v.shape != (len(inner), STRIDE) for v in data.values())):
        raise ValueError("Unmatched G451 inputs")
    shared = np.ones(len(inner), bool)
    for v in data.values():
        if np.isinf(v).any() or np.any(v <= 0):
            raise ValueError("Invalid density in G451")
        shared &= np.isfinite(v).all(axis=1)
    if not shared.any():
        raise ValueError("Empty common region")
    zones = {"full":shared, "inner":shared & inner, "outer":shared & ~inner}
    report = dict(volume_expansion={m:expansion[m]**3 for m in "lq"}, common_parents=int(shared.sum()),
                  omitted_rows=np.flatnonzero(~shared).tolist(), scales={})
    # Keys from g451_amr_mass.restrict use x, y, z order with z varying fastest.
    cubes = {k:v[shared].reshape(-1,16,16,16) for k,v in data.items()}
    for level in range(12,7,-1):
        rows = report["scales"][level] = {}
        for name, zone in zones.items():
            use = zone[shared]
            if not use.any():
                rows[name] = None
                continue
            sample = {k:v if use.all() else v[use] for k,v in cubes.items()}
            row = rows[name] = {m:changes(sample[m+"0"],sample[m+"1"],expansion[m],nbar[m])
                                for m in "lq"}
            row["proper_gain_both"] = int(np.count_nonzero(
                (sample["l1"]/sample["l0"]/expansion["l"]**3 > 1) &
                (sample["q1"]/sample["q0"]/expansion["q"]**3 > 1)))
            for m in "lq":
                np.testing.assert_allclose(row[m]["mass_ratio"],
                    report["scales"][12][name][m]["mass_ratio"], rtol=1.e-12, atol=0)
        if level > 8:
            cubes = {k:average(v) for k,v in cubes.items()}
    return report


def snapshot(root, stage, model, indices, ref):
    number, left, right = WRITERS[stage]
    run = root/f"g451_{stage}_{model}_{left if model=='l' else right}"
    path = run/f"output_{number:05d}/data_{number:05d}.h5"
    if stage == "z39":
        assert {"l":verify_l32_z39, "q":verify_recovered_q39}[model](run) == path
    cfg = fields(run/"effective.nml")
    assert [float(cfg[k].replace("d","e")) for k in ("n_star","del_star","rar_birth_level")] == [1,200,20]
    summary = json.loads((run/"summary.json").read_text())
    assert summary["model"] == model and summary["checkpoint_bytes"] == path.stat().st_size
    assert summary["active_stars"] == summary["cumulative_births"] == summary["sinks"] == 0
    with h5py.File(path) as f:
        h = f["header"].attrs
        a, om, ob, h0, w, sph = (h[k].item() for k in
            ("aexp","omega_m","omega_b","h0","boxlen_ini","mass_sph"))
        np.testing.assert_allclose([om,ob,h0,w,sph*8**12],
            [.315 if model=="l" else .0493017,.0493017,67.36,25.,ob/om],rtol=1.e-6,atol=0)
        assert h["nstep_coarse"].item() == summary["step"] and h["levelmin"].item() == 8
        assert h["nlevelmax"].item() == 20
        np.testing.assert_allclose(a, summary["aexp"],rtol=1.e-12,atol=0)
        refined = parents(f)
        if number < 5 and len(refined):
            raise ValueError("Unexpected early refinement")
        sample = restrict(f, model, indices, sph)
    # Convert the mass unit back to rho/<rho_b>, independently of rounded IC headers.
    gas = sample["gas"].reshape(-1,STRIDE)*(sph*8**12*om/ob)
    complete = np.isfinite(gas).all(axis=1)
    np.testing.assert_allclose(gas[complete].mean(axis=1),ref[complete],rtol=1.e-10,atol=0)
    meta = dict(run=run.name, aexp=a, step=summary["step"], complete=int(complete.sum()),
                split_sites=int(sample["split"].sum()), nbar=ob*RHOC*(h0/100)**2*a**-3*X/MH)
    return path, gas, meta


def run(root, final):
    stages = {"step621":("extend","step621"), "z39":("step621","z39")}[final]
    selection = registration("parent_cells.csv.gz")
    keys = np.fromiter(selection, dtype=np.int64)
    inner = np.array(list(selection.values())) == 2
    parent = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    data, history, paths = {}, {}, {}
    for i,stage in enumerate(stages):
        table = parent if stage == "extend" else np.genfromtxt(stage+".csv.gz",delimiter=",",names=True)
        np.testing.assert_array_equal(table["parent_id"],parent["parent_id"])
        for m in "lq":
            key = m+str(i)
            path, data[key], history[key] = snapshot(root,stage,m,keys,table[m+"_"+stage])
            if i and not (path.parents[1]/paths[m].relative_to(paths[m].parents[1])).samefile(paths[m]):
                raise ValueError("Unrelated restart")
            paths[m] = path
        for quantity in ("aexp","nbar"):
            np.testing.assert_allclose(history["l"+str(i)][quantity],history["q"+str(i)][quantity],
                                       rtol=1.e-11 if quantity=="aexp" else 1.e-6,atol=0)
    expansion = {m:history[m+"1"]["aexp"]/history[m+"0"]["aexp"] for m in "lq"}
    result = measure_pair(data,inner,expansion,{m:history[m+"1"]["nbar"] for m in "lq"})
    result["excluded_parent_ids"] = [int(parent["parent_id"][i]) for i in result.pop("omitted_rows")]
    return dict(history=history,**result)


if __name__ == "__main__":
    assert __debug__
    report = run(Path(sys.argv[1]),sys.argv[2])
    with Path("densities.json").open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        print(file=f)
