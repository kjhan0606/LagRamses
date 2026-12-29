"""Compare initial gas supply for independent z~9 selections in the common box.

Use the CDM identities only for Lambda CDM. For gas, the initial mass
is an upper bound on what can arrive from the mask, not an origin tag.
"""
import csv
import json
from pathlib import Path

import numpy as np

from peak_idtrace import N, CENTRE, origins, read, periodic
from lcdm_g434_trace_density import grid


def density(branch):
    field, off = grid(Path(branch)/"ic8/ic_deltab", 99, 8, box_mpc_h=100.,
                      omega_m={"q":.0493017,"l":.315}[branch])
    assert not off.any() and field.shape == (N,)*3
    gas = 1. + field.T.astype(float)
    assert gas.min() > 0 and np.isfinite(gas).all()
    return gas/gas.mean()


def cdm():
    start, meta = read("start", True)
    sites, check = origins(start, meta["box"])
    prior = json.loads(Path("reference.json").read_text())
    assert check == prior["mapping"] and meta == prior["initial"]
    now, final = read("l", False)
    assert final == prior["endpoint"]
    np.testing.assert_allclose(np.linalg.norm(periodic(now-start),axis=1).max(),
                               prior["max_motion_cells"],rtol=1.e-12)
    final_cell = np.floor(now).astype(np.int32)
    code = np.ravel_multi_index(final_cell.T, (N,)*3)
    ids = np.argsort(code,kind="stable")
    return sites, final_cell, code[ids], ids


def shell(r):
    delta = np.indices((2*r+1,)*3).reshape(3,-1).T-r
    return delta[(delta**2).sum(1)<=r*r]


def arrivals(centre, radius, particles):
    sites, final, keys, ids = particles
    aperture = (centre+shell(radius))%N
    codes = np.ravel_multi_index(aperture.T,(N,)*3)
    lo = np.searchsorted(keys,codes)
    hi = np.searchsorted(keys,codes,side="right")
    ii = np.sort(np.concatenate([ids[i:j] for i,j in zip(lo,hi)]))
    assert len(ii) == np.sum(hi-lo) == len(np.unique(ii))
    assert np.all((periodic(final[ii]-centre)**2).sum(1) <= radius**2)
    union = np.unique(np.vstack((sites[ii],aperture)),axis=0)
    return aperture, ii, union


def containment(centre, seed, mass, gas):
    # A centred sphere must contain the CDM origins and the starting
    # aperture, and have enough initial gas in both models separately.
    minimum = int(np.ceil(np.sqrt(np.max((periodic(seed-centre)**2).sum(1)))))
    for r in range(minimum,33):
        xyz = (centre+shell(r))%N
        if all(gas[b][tuple(xyz.T)].sum() >= .9*mass[b] for b in "lq"):
            return r, len(xyz)
    raise ValueError("radius exceeds search domain")


def run():
    assert [len(shell(i)) for i in (2,4,12)] == [33,257,7153]
    particles = cdm()
    sites, final = particles[:2]
    # Reproduce every ID and endpoint in the earlier rank-two check.
    oracle = np.loadtxt("reference.csv",delimiter=",",skiprows=1,dtype=int)
    _, ii, _ = arrivals(CENTRE,12,particles)
    np.testing.assert_array_equal(np.column_stack((ii+1,sites[ii],final[ii])),oracle[:,:7])
    gas = {b:density(b) for b in "lq"}
    np.testing.assert_allclose(gas["q"].max(),1.0027029502671219,rtol=1.e-12)
    rows, archive = [], {}
    with np.load("catalogue.npz",allow_pickle=False) as cat:
        for selector, total in (("q",56),("l",7649)):
            pos = cat[selector+"_xyz"]
            assert pos.shape == (total,3)
            assert np.all(np.diff(cat[selector+"_at_"+selector][0,:,0]) <= 0)
            for rank, centre in enumerate(pos[:56],start=1):
                for j, radius in enumerate((2,4)):
                    aperture, ii, seed = arrivals(centre,radius,particles)
                    label = f"{selector}{rank:02d}_r{radius}"
                    archive[label+"_ids"] = (ii+1).astype(np.int32)
                    archive[label+"_cells"] = sites[ii].astype(np.uint8)
                    archive[label+"_union"] = seed.astype(np.uint8)
                    rec = dict(selector=selector,rank=rank,radius=radius,
                               x=centre[0],y=centre[1],z=centre[2],
                               particles=len(ii),union_cells=len(seed))
                    mass = {}
                    for b in "lq":
                        v = cat[selector+"_at_"+b][j,rank-1]
                        target = mass[b] = float(v[0]*len(aperture))
                        assert target > 0 and np.isfinite(v).all()
                        for name, xyz in (("cdm",sites[ii]),("union",seed)):
                            available = gas[b][tuple(xyz.T)].sum()
                            rec[f"{b}_{name}_mass"] = available
                            rec[f"{b}_{name}_cap"] = min(1.,available/target)
                        rec[b+"_target"] = target
                        rec[b+"_expansion"] = 1.-v[1]
                        rec[b+"_min_cells90"] = int(np.ceil(.9*target/gas[b].max()))
                    rec["sphere_radius"],rec["sphere_cells"] = containment(centre, seed, mass, gas)
                    if selector=="q" and rank==2:
                        np.testing.assert_array_equal(centre,CENTRE)
                        assert len(ii)==(41,252)[j]
                        np.testing.assert_allclose(mass["q"],(3157.817308163643,7060.410052999567)[j],
                                                   rtol=1.e-12)
                        if j==0:
                            assert len(seed)==50
                    rows.append(rec)
    assert len(rows)==224
    with open("selection.csv","x",newline="") as f:
        out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    np.savez_compressed("traces.npz",**archive)
    with np.load("traces.npz",allow_pickle=False) as saved:
        for k,v in archive.items():
            np.testing.assert_array_equal(saved[k],v)
    report = {}
    for s in "lq":
        for r in (2,4):
            subset = [row for row in rows if row["selector"]==s and row["radius"]==r]
            assert len(subset)==56
            stats = {}
            for b in "lq":
                for name in ("cdm","union"):
                    cap = np.array([row[f"{b}_{name}_cap"] for row in subset])
                    stats[f"{b}_{name}"] = dict(below90=int(sum(cap<.9)),median=float(np.median(cap)),
                                                 below50=int(sum(cap<.5)))
            report[s+str(r)] = stats
    Path("summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    run()
