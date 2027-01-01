"""Trace gas backwards between two verified G451 outputs in ln(a)."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from g451_amr_mass import registration
from g451_compression import compression, neighbor_map
from g451_proper_density import WRITERS
from g451_rank_epoch import verify_l32_z39, verify_recovered_q39
from g451_strain import restrict


def interpolate(mesh, lookup, points):
    """Trilinear samples in level-12 cell-centre indices, periodic across parents.

    Return NaN when a contributing corner lies outside the registered region.
    The first three columns give dx_cell/d ln a. Column 4 is the convergence
    in Hubble units and column 5 is the density relative to the cosmic mean.
    """
    finite = np.isfinite(points).all(axis=1)
    safe = np.where(finite[:, None], points, 0.)
    origin = np.floor(safe).astype(np.int64)
    fraction = safe-origin
    out = np.zeros((len(points),5))
    for corner in range(8):
        bit = np.array([corner&1, (corner>>1)&1, corner>>2])
        weight = np.where(bit, fraction, 1.-fraction).prod(axis=1)
        x,y,z = ((origin+bit) % (16*len(lookup))).T
        parent = lookup[x>>4,y>>4,z>>4]
        finite &= (parent >= 0) | (weight == 0)
        key = 4096*np.maximum(parent,0)+256*(z%16)+16*(y%16)+x%16
        selected = mesh[key]
        selected[weight == 0] = 0.
        out += selected*weight[:,None]
    out[~finite] = np.nan
    return out


def backtrace(meshes, lookup, xyz, endpoint, interval, steps):
    """Second-order Heun integration, with linear time interpolation of rates."""
    if not (0 < interval < np.inf and steps in (1,2)):
        raise ValueError("Expected a positive interval in ln(a) and one or two steps")

    def sample(points, t):
        if t in (0.,1.):
            return interpolate(meshes[int(t)], lookup, points)
        return ((1-t)*interpolate(meshes[0],lookup,points)
                + t*interpolate(meshes[1],lookup,points))

    start = endpoint
    integral = np.zeros(len(xyz))
    x = xyz
    dt = interval/steps
    for j in range(steps):
        t = 1-(j+1)/steps
        guess = sample(x-dt*start[:,:3],t)
        x = x-(dt/2)*(start[:,:3]+guess[:,:3])
        integral += (dt/2)*(start[:,3]+guess[:,3])
        start = sample(x,t)
    distance = np.linalg.norm(x-xyz,axis=1)
    return np.column_stack([np.log(endpoint[:,4]/start[:,4]),integral,distance])


def trace(meshes, lookup, xyz, indices, interval):
    result = np.empty((len(indices),6))
    for i in range(0,len(indices),65536):
        sl = slice(i,i+65536)
        keys = indices[sl]
        cell = keys % 4096
        coords = 16*xyz[keys//4096]+np.column_stack((cell%16,(cell//16)%16,cell//256))
        end = meshes[1][keys]
        for j,count in enumerate((1,2)):
            result[sl,3*j:3*(j+1)] = backtrace(meshes,lookup,coords,end,interval,count)
    return result


def stats(fixed, path, interval, weight):
    """The quoted residual includes spatial, time and hydro discretization errors."""
    if (not len(fixed) or path.shape != (len(fixed),6) or weight.shape != fixed.shape
            or not np.isfinite(path).all() or not np.isfinite(fixed).all()
            or not (np.isfinite(weight) & (weight>0)).all() or not 0 < interval < np.inf):
        raise ValueError("Incomplete path sample")
    single, single_pred, single_dx, moved, pred, dx = path.T
    rms = lambda a: float(np.sqrt(np.mean(a*a)))
    gain = fixed > 0
    material_gain = moved > 3*interval
    agrees = (moved*pred>0) & (single*moved>0) & (single_pred*pred>0)
    opposite = fixed*moved<0
    return dict(count=len(fixed),fixed_mass_gain=int(gain.sum()),
                material_overdensity_gain=int((moved>0).sum()),
                fixed_gain_material_loss=int((gain & (moved<0)).sum()),
                fixed_loss_material_gain=int(((fixed<0) & (moved>0)).sum()),
                opposite_sign_supported_by_continuity=int((agrees & opposite).sum()),
                opposite_sign_below_one_cell=int((agrees & opposite & (dx<1) & (single_dx<1)).sum()),
                direction_agreement_both_steps=int(agrees.sum()),
                material_proper_density_gain=int(material_gain.sum()),
                continuity_proper_density_gain=int((pred>3*interval).sum()),
                proper_gain_both_steps_and_continuity=int((material_gain & (pred>3*interval)
                    & (single>3*interval) & (single_pred>3*interval)).sum()),
                proper_gain_mass_fraction=float(weight[material_gain].sum()/weight.sum()),
                max_material_proper_ratio=float(np.exp(moved.max()-3*interval)),
                displacement_cells_p50_p99_max=np.percentile(dx,[50,99,100]).tolist(),
                paths_below_one_cell=int(((dx<1) & (single_dx<1)).sum()),
                rms_displacement_length_change_cells=rms(dx-single_dx),
                rms_fixed_log_change=rms(fixed),rms_material_log_change=rms(moved),
                rms_advective_difference=rms(fixed-moved),
                rms_log_continuity_residual=rms(moved-pred),
                rms_material_step_change=rms(moved-single),
                mean_fixed_log_change=float(fixed.mean()),mean_material_log_change=float(moved.mean()),
                mean_integrated_convergence=float(pred.mean()))


def load(root, stage, model, lookup, ref, *, writers=WRITERS):
    number, left, right = writers[stage]
    run = root/f"g451_{stage}_{model}_{left if model=='l' else right}"
    file = run/f"output_{number:05d}/data_{number:05d}.h5"
    if stage == "z39":
        assert {"l":verify_l32_z39,"q":verify_recovered_q39}[model](run) == file
    summary = json.loads((run/"summary.json").read_text())
    assert summary["active_stars"] == summary["cumulative_births"] == summary["sinks"] == 0
    row = restrict(file,model,lookup,len(ref))
    rho = row["gas"][0]
    complete = np.isfinite(rho).all(axis=(1,2,3))
    np.testing.assert_allclose(rho[complete].mean(axis=(1,2,3)),ref[complete],rtol=1.e-10,atol=0)
    row["file"] = file
    row["complete"] = complete
    return row


def make_mesh(row, near, complete):
    rho,*velocity = row.pop("gas")
    grid = np.empty((rho.size,5))
    for i,v in enumerate(velocity):
        v[~complete] = np.nan
        v /= row["h"]*row["dx"]
        grid[:,i] = v.ravel()
    grid[:,3] = compression(velocity,near,1,1.).ravel()
    grid[:,4] = rho.ravel()
    grid.reshape(len(rho),4096,5)[~complete] = np.nan
    return grid


def run(root, final):
    stages = {"step621":("extend","step621"),"z39":("step621","z39")}[final]
    selection = registration("parent_cells.csv.gz")
    parent = np.genfromtxt("parent_cells.csv.gz",delimiter=",",names=True)
    xyz = np.column_stack([parent[k] for k in ("ix","iy","iz")]).astype(int)
    np.testing.assert_array_equal(np.ravel_multi_index(xyz.T,(256,)*3),list(selection))
    lookup,near = neighbor_map(xyz)
    rows = {m:[] for m in "lq"}
    with ThreadPoolExecutor(2) as pool:
        for stage in stages:
            ref = parent if stage=="extend" else np.genfromtxt(stage+".csv.gz",delimiter=",",names=True)
            np.testing.assert_array_equal(parent["parent_id"],ref["parent_id"])
            calls = {m:pool.submit(load,root,stage,m,lookup,ref[m+"_"+stage]) for m in rows}
            for m,task in calls.items():
                rows[m].append(task.result())
            np.testing.assert_allclose(rows["l"][-1]["a"],rows["q"][-1]["a"],rtol=1.e-11,atol=0)
        complete = np.logical_and.reduce([r["complete"] for pair in rows.values() for r in pair])
        valid = np.ones(len(selection)*4096,bool)
        snapshots,meshes,interval = {},{},{}
        for m,(start,end) in rows.items():
            old,new = start["file"],end["file"]
            assert (new.parents[1]/old.relative_to(old.parents[1])).samefile(old)
            snapshots[m] = [str(old),str(new)]
            interval[m] = np.log(end["a"]/start["a"])
            meshes[m] = [make_mesh(row,near,complete) for row in (start,end)]
            for grid in meshes[m]:
                valid &= np.isfinite(grid).all(axis=1)
        indices = np.flatnonzero(valid)
        jobs = {m:pool.submit(trace,meshes[m],lookup,xyz,indices,interval[m]) for m in rows}
        results = {m:f.result() for m,f in jobs.items()}

    coverage = {m:np.isfinite(r).all(axis=1) for m,r in results.items()}
    shared = coverage["l"] & coverage["q"]
    report = dict(stages=stages, snapshots=snapshots, interval_ln_a=interval,
                  complete_parents=int(complete.sum()), common_centres=len(indices),
                  usable_paths={m:int(use.sum()) for m,use in coverage.items()},
                  common_paths=int(shared.sum()),zones={})
    core = parent["intersection"][indices//4096] == 1
    for zone,mask in (("all",shared),("inner",shared & core),("outer",shared & ~core)):
        keys = indices[mask]
        rows_out = report["zones"][zone] = {}
        for m,(early,late) in meshes.items():
            fixed = np.log(late[keys,4]/early[keys,4])
            rows_out[m] = stats(fixed,results[m][mask],interval[m],late[keys,4])
        a,b = (results[m][mask,3] for m in "lq")
        rows_out["material_overdensity_gain_both"] = int(((a>0)&(b>0)).sum())
        rows_out["material_overdensity_opposite"] = int((a*b<0).sum())
    return report


if __name__ == "__main__":
    assert __debug__
    report = run(Path(sys.argv[1]),sys.argv[2])
    with Path("paths.json").open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        print(file=f)
