"""Compare fixed-volume gas contrast with its own initial pattern at a zoom site."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from peak_seed_force_audit import read


def snapshot_number(site, model, step, default):
    if site == "l_PP" and model == "q" and step == 320:
        from peak_q320_route import routed_number
        return routed_number(Path(site, model))
    return default


def snapshot(label, number, step, level=14, root=None, centre=(8224,8224,8224), *, velocity=False, padding=0):
    assert level in (13,14)
    assert isinstance(padding, int) and padding >= 0
    width = 2**(level-7) + 2*padding
    # Centre is a mesh vertex in L14 coordinates, even for an L13 read.
    centre = np.asarray(centre)
    assert centre.shape==(3,) and np.issubdtype(centre.dtype,np.integer)
    assert np.all(centre % (2**(14-level))==0)
    first = centre//(2**(14-level))-width//2
    path = Path(root or label, f"output_{number:05d}")
    info = dict(tuple(s.strip() for s in line.split("="))
                for line in (path/f"info_{number:05d}.txt").read_text().splitlines() if line.count("=")==1)
    ob = float(info["omega_b"])
    rho = np.full((width,)*3, np.nan)
    file = path/f"data_{number:05d}.h5"
    with h5py.File(file) as f:
        attr = f["header"].attrs
        a, om = [float(np.asarray(attr[k]).item()) for k in ("aexp","omega_m")]
        np.testing.assert_allclose([float(info["aexp"]),ob,om],[a,.0493017,.315 if label=="l" else .0493017],rtol=1e-7)
        if label!="l":
            assert attr["nstep_coarse"].item()==attr["qumond_source_generation"].item()==step
        if velocity:
            from ramses_snapshot_units import M_PER_KPC, physical_units
            units = physical_units(file, a, attr["boxlen_ini"].item(), attr["h0"].item(), om)
            km_s = units.box_kpc * M_PER_KPC / units.time_seconds / 1000
            vel = np.full((3, *rho.shape), np.nan)
        g,u = f[f"amr/level_{level}"],f[f"hydro/level_{level}"]
        parents = grid_parent_coordinates(np.column_stack([g[f"xg_{j}"][:] for j in (1,2,3)]),level)
        for start in range(0,len(parents),65536):
            sl = slice(start*8,(start+65536)*8)
            i = np.flatnonzero(g["son_flag"][sl]==0)
            xyz = 2*parents[start+i//8]+CHILD_BITS[i%8]-first
            keep = np.all((xyz>=0)&(xyz<width),axis=1)
            if not keep.any():
                continue
            i,pos = i[keep],tuple(xyz[keep].T)
            assert np.unique(np.ravel_multi_index(pos,rho.shape)).size==len(i) and np.isnan(rho[pos]).all()
            val = u["uold_1"][sl][i]
            assert (val>0).all() and (u["uold_18" if label=="l" else "uold_19"][sl][i]>.5*val).all()
            rho[pos] = val
            if velocity:
                for j in range(3):
                    vel[j][pos] = (u[f"uold_{j+2}"][sl][i] / val) * km_s
    assert np.isfinite(rho).all()
    if velocity:
        assert np.isfinite(vel).all()
        return a, rho*(om/ob)-1, vel
    return a, rho*(om/ob)-1


def fit(x,y):
    norm = np.linalg.norm
    beta = (x@y)/(x@x)
    residual = y-beta*x
    np.testing.assert_allclose(norm(y)**2,(beta*norm(x))**2+norm(residual)**2,rtol=1e-12,atol=0)
    return dict(initial_rms=np.std(x), final_rms=np.std(y), rms_ratio=norm(y)/norm(x),
                projection=beta, cosine=(x@y)/(norm(x)*norm(y)), orthogonal_rms=norm(residual)/np.sqrt(x.size),
                change_rms=norm(y-x)/np.sqrt(x.size))


def analyse(inputs, outputs):
    result = {}
    for count in (32,16,8):
        w=len(inputs["q"])//count
        xyz=np.indices((count,)*3).reshape(3,-1).T
        basis=np.linalg.qr(np.column_stack((np.ones(len(xyz)),xyz-xyz.mean(0))),mode="reduced")[0]
        def project(x):
            v=x.reshape(count,w,count,w,count,w).mean((1,3,5)).ravel()
            v-=v.mean()
            return dict(centered=v, detrended=v-basis@(basis.T@v))
        start={k:project(v) for k,v in inputs.items()}
        end={k:project(v) for k,v in outputs.items()}
        row=result[count]=dict(comoving_kpc_h=100000*2/256/count)
        for method in ("centered","detrended"):
            stats=row[method]={}
            for k,v in end.items():
                stats[k]=fit(start["q" if k=="n" else k][method],v[method])
            if "n" in end:
                stats["q_minus_n"]=fit(start["q"][method],end["q"][method]-end["n"][method])
    return result


if __name__=="__main__":
    mode=sys.argv[1]
    assert mode in ("pilot","early","segment")
    test=fit(np.array([1.,0,-1,0]),np.array([2.,1,-2,-1]))
    np.testing.assert_allclose([test["projection"],test["orthogonal_rms"]],[2.,np.sqrt(.5)])
    inputs={k:read(k, root="seed").astype(float) for k in "ql"}
    outputs={}
    epochs=[]
    for k in ("ql" if mode=="segment" else "qnl"):
        a,outputs[k]=snapshot(k,2 if mode=="segment" and k=="q" else 1,160 if mode=="segment" else 8)
        epochs.append(a)
    np.testing.assert_allclose(epochs,epochs[0] if mode=="segment" else .01007596192292711,rtol=1e-10,atol=0)
    assert .01007596<a<.02
    rows=analyse(inputs,outputs)
    if mode!="pilot":
        ref=json.loads(Path("reference.json").read_text())
        for k in "ql":
            for key,r in (("centered","centered"),("detrended","residual")):
                np.testing.assert_allclose(rows[32][key][k]["initial_rms"],ref[k][r]["sigma"],rtol=1e-8,atol=0)
    print(json.dumps(dict(mode=mode,a=epochs,rows=rows),indent=2,allow_nan=False))
