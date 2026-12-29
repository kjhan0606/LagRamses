"""Quarantined sensitivity test. Never certify or restart the failed half-step parent."""
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

from peak_z9_flow import N, read_mesh
from peak_z9_peaks import EPOCH, SHIFTS, locate, masks, measure, rates, sphere, test


def disagreements(root, steps):
    """Apply the original dual tolerance. Log units of 2**-73, not ULPs of unknown cell energies."""
    errors = []
    total_diff = Counter()
    for rank in range(16):
        with Path(root, f"rank_{rank}.log").open() as stream:
            rows = (s.split() for s in stream if s.startswith(("PEAK_EINT_STAGE ", "PEAK_TOTAL ")))
            for k in range(steps):
                states, totals = [], []
                for stage in range(7):
                    row = next(rows)
                    assert row[0] == "PEAK_EINT_STAGE" and list(map(int, row[1:6])) == [rank+1,k,8,stage,2**20]
                    assert len(row) == 10 and math.isfinite(float(row[8]))
                    if stage != 1:
                        assert int(row[6]) == 0 and float(row[8]) > 0 and float(row[9]) == 0
                    states.append((int(row[7]), float(row[8])))
                    total = next(rows)
                    assert total[0] == "PEAK_TOTAL" and list(map(int,total[1:4])) == [rank+1,k,stage]
                    totals.append(tuple(map(float,total[4:])))
                    assert len(totals[-1]) == 5 and all(map(math.isfinite,totals[-1]))
                for i in (2,5):
                    cell, x = states[i]
                    other, y = states[i+1]
                    if not math.isclose(x,y,rel_tol=1.e-8,abs_tol=1.e-22):
                        errors.append(dict(step=k,rank=rank,stage=i,cell=cell,other=other,
                                           predicted=x,stored=y,signed_difference=y-x,
                                           relative=abs(x-y)/max(x,y),scaled=math.ldexp(y-x,73),
                                           equal_rank_sums=totals[i]==totals[i+1]))
                for j,(a,b) in enumerate(zip(totals[2],totals[3],strict=True)):
                    if a != b:
                        total_diff[str(j)] += 1
            assert next(rows,None) is None
    archived = json.loads(Path(root,"precision.json").read_text())
    assert archived["steps"] == steps and archived["nonpositive_count"] == 0
    assert all(a < b for a,b in zip(archived["maximum"],archived["limits"],strict=True))
    assert len(errors) == archived["thermal_mismatches"]
    assert all(e["stage"] == 2 and e["cell"] == e["other"] for e in errors)
    return dict(rank_steps=16*steps, unequal_sums_2_to_3=total_diff,errors=errors)


def all_fits(cube, meta, xyz, table):
    # Follow peak_z9_supply. Shift centres, drop the heaviest cell or vary weights separately.
    largest = []
    for r, data in zip((2,4),table,strict=True):
        dx = sphere(r)
        sep = dx*meta["proper_cell_mpc"]
        h = meta["hubble_kms_mpc"]
        positions = np.concatenate([xyz[:,None,:],xyz[:,None,:]+SHIFTS],axis=1)
        idx = (positions.reshape(-1,1,3)+dx)%N
        g = cube[tuple(idx.transpose(2,0,1))]
        m, v = g[...,0], g[...,1:4]
        last = rates(m,v,sep,h)[:,-1].reshape(-1,7)
        np.testing.assert_allclose(last[:,0],data[:,4],rtol=1.e-10,atol=1.e-11)
        cut = m[::7].copy()
        cut[np.arange(len(xyz)),cut.argmax(axis=1)] = 0
        largest.append(np.maximum.reduce([last.max(1),rates(cut,v[::7],sep,h)[:,-1],
                                           rates(np.ones_like(cut),v[::7],sep,h)[:,-1]]))
    return np.asarray(largest)


def compare():
    test()
    result = {"status":"DIAGNOSTIC ONLY. Job 1797701 failed the energy audit. No convergence claim."}
    result["thermal"] = {k:disagreements(k,n) for k,n in (("q",1448),("failed",2896))}
    assert len(result["thermal"]["failed"]["errors"]) == 12
    assert not result["thermal"]["q"]["errors"]
    roots = ("q","failed")
    fields = {k:read_mesh(k,EPOCH) for k in roots}
    result["epochs"] = {k:fields[k][1] for k in roots}
    positions = {k:locate(fields[k][0][...,0])[0] for k in roots}
    prior = np.load("prior.npz",allow_pickle=False)
    np.testing.assert_array_equal(positions["q"],prior["q_xyz"])
    result["same_centres"] = len(set(map(tuple,positions["q"])) & set(map(tuple,positions["failed"])))
    arrays = {}
    for src, xyz in positions.items():
        arrays[src+"_xyz"] = xyz
        report = result[src+"_selection"] = {"n":len(xyz)}
        flags = {}
        for k,(cube, meta) in fields.items():
            t = np.stack([measure(cube, meta, xyz, r) for r in (2,4)])
            if src == k == "q":
                np.testing.assert_allclose(t,prior["q_at_q"],rtol=1.e-10,atol=1.e-11)
            largest = all_fits(cube,meta,xyz,t)
            assert np.isfinite(largest).all()
            arrays[src+"_at_"+k] = t
            arrays[src+"_max_rate_"+k] = largest
            flags[k] = masks(t)
            flags[k]["all_fits"] = flags[k]["stable_core"] & (largest<0).all(0)
            report[k] = {name:int(v.sum()) for name,v in flags[k].items()}
            report[k]["all_fits_ranks"] = (np.flatnonzero(flags[k]["all_fits"])+1).tolist()
        report["changed_ranks"] = {name:(np.flatnonzero(v!=flags["failed"][name])+1).tolist()
                                    for name,v in flags["q"].items()}
        delta = arrays[src+"_at_failed"][:,:,1] - arrays[src+"_at_q"][:,:,1]
        report["rms_delta_C"] = np.sqrt(np.mean(delta**2,axis=1)).tolist()
        report["max_abs_delta_C"] = np.max(abs(delta),axis=1).tolist()
    assert result["q_selection"]["q"]["all_fits_ranks"] == [2,4]
    np.savez_compressed("diagnostic.npz",**arrays)
    Path("diagnostic.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    compare()
