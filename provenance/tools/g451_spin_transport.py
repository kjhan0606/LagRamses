"""Freeze the G451 z~49 gas and compare transport increments in the same apertures."""
import json
from pathlib import Path
import subprocess
import tempfile
import sys

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, physical_units

METHODS = ("llf1", "llf9", "hllc1", "llf0")
LEVEL = 12
N = 96


def support(valid):
    """Each 2x2x2 output oct needs the full 6x6x6 input stencil."""
    n = len(valid)-4
    if valid.shape != (n+4,)*3 or n%2 or n<4:
        raise ValueError("Invalid padded oct array")
    octs = valid.reshape((n//2+2,2)*3).all(axis=(1,3,5))
    keep = np.lib.stride_tricks.sliding_window_view(octs,(3,3,3)).all(axis=(3,4,5))
    return keep.repeat(2,0).repeat(2,1).repeat(2,2)


def extract(path, model, recorded):
    peak = recorded["peaks"]["intersection"]
    assert peak["inner"] and model in ("l","q") and N%4==0
    side = 2**LEVEL
    centre = np.asarray(peak["xyz_box"])*side
    assert peak["level"]==LEVEL and np.all(centre%1==.5)
    # Keep even indices at oct boundaries. Distances refer to the actual peak.
    start = 2*(centre.astype(int)//2)-N//2
    u = np.full((5,)+(N+4,)*3,np.nan)
    touched = np.zeros(u.shape[1:],bool)
    with h5py.File(path,"r") as f:
        def attr(name):
            return np.asarray(f["header"].attrs[name]).item()
        flag = np.asarray(f["header"].attrs.get("qumond_force_enabled",0)).item()
        assert attr("nstep_coarse")==recorded["step"] and flag==int(model=="q")
        if model=="q":
            assert attr("qumond_source_generation")==recorded["step"]
        np.testing.assert_allclose(attr("omega_m"),.315 if model=="l" else .0493017,rtol=1.e-6)
        a = attr("aexp")
        np.testing.assert_allclose(a,.020007157295233967,rtol=1.e-11,atol=0.)
        units = physical_units(path,a,attr("boxlen_ini"),attr("h0"),attr("omega_m"))
        dx = units.box_kpc/side
        np.testing.assert_allclose(dx,peak["width_kpc"],rtol=1.e-11,atol=0.)
        mesh = f[f"amr/level_{LEVEL}"]
        gas = f[f"hydro/level_{LEVEL}"]
        for i in range(0,len(mesh["xg_1"]),32768):
            grid = slice(i,i+32768)
            cells = slice(8*i,8*grid.stop)
            xyz = np.column_stack([mesh[f"xg_{d}"][grid] for d in (1,2,3)])
            origin = (2*grid_parent_coordinates(xyz,LEVEL)-start+2)%side
            selected = np.flatnonzero((origin<N+4).all(axis=1))
            if not len(selected):
                continue
            index = (8*selected[:,None]+np.arange(8)).ravel()
            leaf = mesh["son_flag"][cells][index]==0
            coords = (origin[selected,None,:]+CHILD_BITS).reshape(-1,3)[leaf]
            ix = tuple(coords.T)
            assert not touched[ix].any() and len(np.unique(np.ravel_multi_index(ix,touched.shape)))==len(coords)
            touched[ix] = True
            for j in range(5):
                u[j][ix] = gas[f"uold_{j+1}"][cells][index[leaf]]
    assert np.isfinite(u[:,touched]).all()
    centre_cell = tuple(centre.astype(int)-start+2)
    assert touched[centre_cell]
    # Missing leaves cannot enter a reported stencil. Duplicate one physical
    # state for unused lanes so the vectorized kernel never sees NaNs.
    u[:,~touched] = u[(slice(None),)+centre_cell][:,None]
    xyz = (np.moveaxis(np.indices((N,)*3),0,-1)+start+.5-centre)*dx
    return u, support(touched), xyz, units


def primitive(u):
    if not np.isfinite(u).all() or u[0].min()<=0:
        raise ValueError("Invalid gas state")
    v = u[1:4]/u[0]
    return v, u[4]/u[0]-.5*np.sum(v*v,axis=0)


def spin(pos, state):
    """Specific angular momentum relative to the instantaneous gas centroid and bulk."""
    m = state[0]
    centre = np.average(pos,axis=0,weights=m)
    momentum = state[1:4].T
    bulk = momentum.sum(0)/m.sum()
    j = np.cross(pos-centre,momentum-m[:,None]*bulk).sum(0)/m.sum()
    return j,bulk


def aperture(pos, state, du, velocity):
    """All methods use the same cells for a given model and aperture."""
    j, bulk = spin(pos,state)
    frame = j/np.linalg.norm(j) if np.linalg.norm(j)>0 else None
    report = dict(specific_j_kpc_kms=(j*velocity).tolist(),bulk_kms=(bulk*velocity).tolist())
    delta = {}
    for name,change in zip(METHODS,du,strict=True):
        after = state+change
        _, e = primitive(after)
        failed = int((e<=0).sum())
        row = report[name] = dict(nonpositive_thermal_cells=failed,
                                  minimum_specific_thermal_km2_s2=float(e.min()*velocity**2))
        if failed:
            continue
        delta[name] = (spin(pos,after)[0]-j)*velocity
        row.update(delta_j_kpc_kms=delta[name].tolist(),
                   fractional_mass_change=float(change[0].sum()/state[0].sum()))
    for label,trial,ref in (("limiter","llf9","llf1"),("solver","llf1","hllc1"),
                            ("combined","llf9","hllc1")):
        report[label] = None
        if trial in delta and ref in delta:
            diff = delta[trial]-delta[ref]
            report[label] = dict(vector_kpc_kms=diff.tolist(),norm_kpc_kms=float(np.linalg.norm(diff)),
                                 along_initial_spin_kpc_kms=float(frame@diff) if frame is not None else None)
    if all(report[key] is not None for key in ("limiter","solver","combined")):
        np.testing.assert_allclose(np.add(report["limiter"]["vector_kpc_kms"],report["solver"]["vector_kpc_kms"]),
                                   report["combined"]["vector_kpc_kms"],rtol=1.e-12,atol=1.e-15)
    return report


def paired(left,right):
    """Compare spin magnitudes about separate peaks, never subtract local projections."""
    result = []
    for l,q in zip(left,right,strict=True):
        assert l["radius_proper_kpc"]==q["radius_proper_kpc"]
        if l["status"]!="measured" or q["status"]!="measured":
            continue
        for a,b in zip(l["steps"],q["steps"],strict=True):
            assert a["dt_code"]==b["dt_code"]
            jl,jq = (np.asarray(s["specific_j_kpc_kms"]) for s in (a,b))
            contrast = dict(initial=float(np.linalg.norm(jq)-np.linalg.norm(jl)))
            for key in METHODS:
                contrast[key] = None
                if all("delta_j_kpc_kms" in s[key] for s in (a,b)):
                    contrast[key] = float(np.linalg.norm(jq+b[key]["delta_j_kpc_kms"])
                                          -np.linalg.norm(jl+a[key]["delta_j_kpc_kms"]))
            change = None
            if contrast["llf9"] is not None and contrast["hllc1"] is not None:
                change = contrast["llf9"]-contrast["hllc1"]
            result.append(dict(radius_proper_kpc=l["radius_proper_kpc"],dt_code=a["dt_code"],
                               q_minus_l_spin_magnitude_kpc_kms=contrast,
                               llf9_minus_hllc1_contrast_kpc_kms=change))
    return result


def probe(binary,u,dx,dt):
    n = u.shape[1]-4
    assert u.shape==(5,n+4,n+4,n+4) and n%2==0 and 4<=n<=128
    with tempfile.TemporaryDirectory(dir=".") as folder:
        with (Path(folder)/"patch.bin").open("xb") as out:
            np.array([n],np.int32).tofile(out)
            np.array([dx,dt],np.float64).tofile(out)
            u.transpose(0,3,2,1).astype(np.float64,copy=False).tofile(out)
        subprocess.run([binary.resolve()],cwd=folder,check=True,stdout=sys.stderr)
        changes = np.fromfile(Path(folder)/"flux.bin").reshape(2,4,5,n,n,n).transpose(0,1,2,5,4,3)
        assert np.isfinite(changes).all()
        return changes


def main():
    stage,l,q = Path("snapshots.txt").read_text().split()
    assert stage=="step621"
    prior = json.loads(Path("report.json").read_text())
    assert prior["stage"]==stage
    curves = {}
    for model,path in (("l",l),("q",q)):
        u,valid,pos,units = extract(Path(path),model,prior["models"][model])
        v,e = primitive(u)
        assert e.min()>1.e-20 and u[0].min()>1.e-10
        rate = np.max(abs(v).sum(0)+3*np.sqrt((10./9)*e))
        curves[model] = (u,valid,pos,units,rate)
    dx = 2.**-LEVEL
    dt = min(.0425,.2*dx/max(data[-1] for data in curves.values()))
    result = dict(dt_code=dt,level=LEVEL,source=stage,models={},
                  scope="Single gas transport increment only. No gravity, expansion, sources or AMR interfaces.",
                  centres={k:prior["models"][k]["peaks"]["intersection"] for k in curves})
    for model,(u,valid,pos,units,rate) in curves.items():
        binary = Path("probe_"+model)
        check = np.zeros((5,12,12,12))
        check[0] = 1.
        check[4] = 1.e-8
        assert not probe(binary,check,dx,dt).any()
        check[0,6:] = 1.1
        contact = probe(binary,check,dx,dt)
        assert np.max(abs(contact[:,2,0]))<1.e-12 and contact[0,0,0,3,0,0]>0.
        changes = probe(binary,u,dx,dt)
        velocity = units.box_kpc*M_PER_KPC/units.time_seconds/1000.
        result["models"][model] = rows = []
        for radius in (.5,1.,2.,4.,8.):
            assert radius < (N//2-1)*units.box_kpc*dx
            mask = np.linalg.norm(pos,axis=-1)<=radius
            count = int(mask.sum())
            use = valid & mask
            row = dict(radius_proper_kpc=radius,expected=count,complete_stencils=int(use.sum()))
            rows.append(row)
            if not np.all(valid[mask]):
                row["status"] = "incomplete_same_level_stencils"
                continue
            state = u[:,2:-2,2:-2,2:-2][:,use]
            row.update(status="measured",steps=[])
            for i,change in enumerate(changes):
                entry = aperture(pos[use],state,change[:,:,use],velocity)
                entry.update(dt_code=dt/2**i,dt_myr=dt*units.time_seconds/2**i/3.15576e13)
                row["steps"].append(entry)
    result["common_radii_kpc"] = [l["radius_proper_kpc"] for l,q in zip(*result["models"].values(),strict=True)
                                  if l["status"]==q["status"]=="measured"]
    result["paired"] = paired(result["models"]["l"],result["models"]["q"])
    result["coverage"] = "common" if result["paired"] else "no_common_complete_apertures"
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    assert __debug__
    main()
