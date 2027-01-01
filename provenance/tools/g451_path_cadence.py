"""Compare paths with and without the recorded middle velocity field."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from g451_pathlines import WRITERS, interpolate, load, make_mesh, neighbor_map, registration

SOURCES = dict(WRITERS, resume=(2,1802556,1802555))
SERIES = {"step621":("resume","extend","step621"), "z39":("extend","step621","z39")}


def substitute(grids, times):
    """Omit the middle field at the exact same integration nodes."""
    a,b,c = times
    if not (0 < a < b < c < np.inf):
        raise ValueError("Invalid scale factors")
    w = np.log(b/a)/np.log(c/a)
    # Only the velocities and convergence enter. Both densities are read at endpoints.
    return (1-w)*grids[0]+w*grids[2]


def path(grids, lookup, xyz, end, times):
    """One Heun step per interval, propagating the corrected position across the join."""
    x, state = xyz, end
    integral = np.zeros(len(x))
    for j in (1,0):
        dt = np.log(times[j+1]/times[j])
        guess = interpolate(grids[j],lookup,x-dt*state[:,:3])
        x = x-(dt/2)*(state[:,:3]+guess[:,:3])
        integral += (dt/2)*(state[:,3]+guess[:,3])
        state = interpolate(grids[j],lookup,x)
    return x, np.log(end[:,4]/state[:,4]), integral


def compare(grids, lookup, xyz, indices, times):
    predicted = substitute(grids,times)
    interp = (grids[0],predicted,grids[2])
    result = np.empty((len(indices),5))
    for i in range(0,len(indices),65536):
        sl = slice(i,i+65536)
        keys = indices[sl]
        cell = keys%4096
        x = 16*xyz[keys//4096]+np.column_stack((cell%16,(cell//16)%16,cell//256))
        end = grids[2][keys]
        start, observed, integral = path(grids,lookup,x,end,times)
        other, omitted, estimate = path(interp,lookup,x,end,times)
        result[sl] = np.column_stack([observed,integral,omitted,estimate,
                                      np.linalg.norm(start-other,axis=1)])
    return result


def measure(sample, fixed, interval):
    if not (len(fixed) and sample.shape==(len(fixed),5) and np.isfinite(sample).all()
            and np.isfinite(fixed).all() and 0 < interval < np.inf):
        raise ValueError("Invalid common sample")
    full,full_pred,thin,thin_pred,error = sample.T
    rms = lambda v: float(np.sqrt(np.mean(v*v)))
    result = dict(count=len(fixed), fixed_gain=int((fixed>0).sum()),
                  reversed_material_sign=int((full*thin<0).sum()),
                  reversed_continuity_sign=int((full_pred*thin_pred<0).sum()),
                  opposite_fixed_both_cadences=int(((fixed*full<0)&(fixed*thin<0)).sum()),
                  opposite_fixed_both_cadences_and_integrals=int(((fixed*full<0)&(fixed*thin<0)
                      &(fixed*full_pred<0)&(fixed*thin_pred<0)).sum()),
                  origin_shift_cells_rms=rms(error),
                  origin_shift_cells_p99=float(np.percentile(error,99)),
                  rms_log_change_difference=rms(full-thin),
                  rms_integral_difference=rms(full_pred-thin_pred))
    for name,delta,estimate in (("three_outputs",full,full_pred),("two_outputs",thin,thin_pred)):
        result[name] = dict(rms_log_change=rms(delta), rms_integral=rms(estimate),
            rms_continuity_residual=rms(delta-estimate), mean_residual=float(np.mean(delta-estimate)),
            relative_density_gain=int((delta>0).sum()), physical_density_gain=int((delta>3*interval).sum()),
            continuity_physical_gain=int((estimate>3*interval).sum()),
            peak_physical_ratio=float(np.exp(delta.max()-3*interval)),
            opposite_fixed=int((delta*fixed<0).sum()))
    return result


def run(root, final):
    stages = SERIES[final]
    selection = registration("parent_cells.csv.gz")
    parent = np.genfromtxt("parent_cells.csv.gz",delimiter=",",names=True)
    xyz = np.column_stack([parent[k] for k in ("ix","iy","iz")]).astype(int)
    np.testing.assert_array_equal(np.ravel_multi_index(xyz.T,(256,)*3),list(selection))
    lookup,near = neighbor_map(xyz)
    rows = {m:[] for m in "lq"}
    with ThreadPoolExecutor(2) as pool:
        for stage in stages:
            ref = parent if stage in ("resume","extend") else np.genfromtxt(stage+".csv.gz",delimiter=",",names=True)
            np.testing.assert_array_equal(parent["parent_id"],ref["parent_id"])
            tasks = {m:pool.submit(load,root,stage,m,lookup,ref[m+"_"+stage],writers=SOURCES) for m in rows}
            for m,task in tasks.items():
                rows[m].append(task.result())
            np.testing.assert_allclose(rows["l"][-1]["a"],rows["q"][-1]["a"],rtol=1.e-11,atol=0)
        complete = np.logical_and.reduce([r["complete"] for series in rows.values() for r in series])
        valid = np.ones(len(selection)*4096,bool)
        snapshots,meshes,times = {},{},{}
        for m,series in rows.items():
            files = [r["file"] for r in series]
            for old,new in zip(files,files[1:]):
                assert (new.parents[1]/old.relative_to(old.parents[1])).samefile(old)
            snapshots[m] = list(map(str,files))
            times[m] = [r["a"] for r in series]
            meshes[m] = [make_mesh(r,near,complete) for r in series]
            for grid in meshes[m]:
                valid &= np.isfinite(grid).all(axis=1)
        indices = np.flatnonzero(valid)
        jobs = {m:pool.submit(compare,meshes[m],lookup,xyz,indices,times[m]) for m in rows}
        results = {m:f.result() for m,f in jobs.items()}

    coverage = {m:np.isfinite(r).all(axis=1) for m,r in results.items()}
    shared = coverage["l"] & coverage["q"]
    report = dict(stages=stages,snapshots=snapshots,aexp=times,complete_parents=int(complete.sum()),
                  common_centres=len(indices),usable_paths={m:int(u.sum()) for m,u in coverage.items()},
                  common_paths=int(shared.sum()),zones={})
    core = parent["intersection"][indices//4096] == 1
    for zone,mask in (("all",shared),("inner",shared & core),("outer",shared & ~core)):
        keys = indices[mask]
        output = report["zones"][zone] = {}
        for m,(early,_,late) in meshes.items():
            fixed = np.log(late[keys,4]/early[keys,4])
            output[m] = measure(results[m][mask],fixed,np.log(times[m][2]/times[m][0]))
    return report


if __name__ == "__main__":
    assert __debug__
    report = run(Path(sys.argv[1]),sys.argv[2])
    with Path("cadence.json").open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        print(file=f)
