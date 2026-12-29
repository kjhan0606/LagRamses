"""Gas convergence on the common G451 level-12 mesh. No grid interpolation."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_wave_pair import get_modes, planes, waves, FIELDS, OM
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates, CHILD_BITS
from lcdm_g434_trace_density import grid, traced
from ramses_snapshot_units import physical_units, M_PER_KPC
from zoom_paired_ages import read_info

STEPS = (1,2,4)


def rows(x):
    return x.reshape(len(x),16,16,16)


def neighbor_map(xyz):
    lookup = np.full((256,)*3,-1,np.int32)
    lookup[tuple(xyz.T)] = np.arange(len(xyz))
    assert np.count_nonzero(lookup>=0)==len(xyz)
    near = []
    for i in range(3):
        d = np.eye(3,dtype=int)[i]
        near.append([lookup[tuple(((xyz+s*d)%256).T)] for s in (-1,1)])
    return lookup, near


def shifted(x,axis,indices,step):
    # x stored in parent,z,y,x order. Never wrap inside an individual parent.
    view = np.moveaxis(x,3-axis,1)
    a = np.roll(view,-step,axis=1)
    dest = slice(-step,None) if step>0 else slice(None,-step)
    src = slice(None,step) if step>0 else slice(step,None)
    a[:,dest] = view[indices,src]
    a[indices<0,dest] = np.nan
    return np.moveaxis(a,1,3-axis)


def compression(v,near,step,h):
    # h in km/s is the Hubble flow across one cell. Positive C denotes convergence.
    out = np.zeros_like(v[0],dtype=float)
    for i,f in enumerate(v):
        minus,plus = near[i]
        out += shifted(f,i,minus,-step)-shifted(f,i,plus,step)
    return out/(2*step*h)


def check():
    xyz = np.indices((2,2,2)).reshape(3,-1).T
    _,near = neighbor_map(xyz)
    z,y,x = np.indices((16,)*3,dtype=float)
    a,b,c = [p+16*xyz[:,i,None,None,None] for i,p in enumerate([x,y,z])]
    for step in STEPS:
        test = compression(np.stack((-a+2*b,-2*b-2*a,-3*c)),near,step,1.)
        assert np.isfinite(test).sum()==(32-2*step)**3
        np.testing.assert_array_equal(test[np.isfinite(test)],6.)


def initial(seed,m,xyz,om):
    base = seed/m/"ics/level_012"
    mask,start = grid(base/"ic_refmap",99,omega_m=om)
    fields = []
    for name in FIELDS:
        data,offset = grid(base/name,99,omega_m=om)
        np.testing.assert_array_equal(start,offset)
        fields.append(rows(traced(mask,data,start,xyz)))
    fields[0] += 1
    a = .01
    dx = 25.*1000*a/(.6736*4096)
    return fields,dx,67.36*np.sqrt(om/a**3+1-om)/1000


def evolved(path,m,stage,om,lookup,prior):
    meta = read_info(path.with_name("info_"+path.stem[-5:]+".txt"))
    n = prior["common_parents"]
    fields = np.full((4,n,4096),np.nan)
    with h5py.File(path,"r") as f:
        att = f["header"].attrs
        a,h0,box,ob = [float(att[k].item()) for k in ("aexp","h0","boxlen_ini","omega_b")]
        # The extended GRAFIC header stores the initial cosmology in single precision.
        # Compare the realized parameters to the model, then use the snapshot values.
        recorded = float(att["omega_m"].item())
        np.testing.assert_allclose([h0,recorded,box,ob],[67.36,om,25.,OM],rtol=1e-6,atol=0)
        om = recorded
        np.testing.assert_allclose([a,h0,om],[meta["aexp"],meta["H0"],meta["omega_m"]],
                                   rtol=1e-12,atol=0)
        np.testing.assert_allclose(1/a-1,prior["redshift"][stage],rtol=1e-10,atol=0)
        assert meta["nstep_coarse"]==att["nstep_coarse"].item()
        units = physical_units(path,a,box,h0,om)
        scale = units.box_kpc*M_PER_KPC/units.time_seconds/1000
        hubble = h0*np.sqrt(om/a**3+meta["omega_k"]/a**2+meta["omega_l"])/1000
        mesh,gas = f["amr"]["level_12"],f["hydro"]["level_12"]
        used = 0
        for start in range(0,len(mesh["xg_1"]),32768):
            sl = slice(8*start,8*(start+32768))
            leaf = np.flatnonzero(mesh["son_flag"][sl]==0)
            xyz = np.column_stack([mesh[f"xg_{i}"][start:start+32768] for i in (1,2,3)])
            pos = 2*grid_parent_coordinates(xyz,12)[leaf//8]+CHILD_BITS[leaf%8]
            parent = lookup[tuple((pos>>4).T)]
            valid = parent>=0
            if not valid.any():
                continue
            ids = leaf[valid]
            p = parent[valid]
            x,y,z = (pos[valid]%16).T
            index = 256*z+16*y+x
            rho = gas["uold_1"][sl][ids]
            tracer = gas["uold_18" if m=="l" else "uold_19"][sl][ids]
            assert (rho>0).all() and (tracer>.5*rho).all()
            fields[0,p,index] = rho*om/ob
            for i in (1,2,3):
                fields[i,p,index] = gas[f"uold_{1+i}"][sl][ids]*scale/rho
            used += len(ids)
    assert used==n*4096 and np.isfinite(fields).all()
    return fields.reshape(4,n,16,16,16),units.box_kpc/4096,hubble


def rms(x):
    return np.sqrt(np.mean(x*x))


def describe(x,d):
    return dict(cells=len(x),mean=x.mean(),rms=rms(x),std=x.std(),minimum=x.min(),maximum=x.max(),
                p01_p50_p99=np.percentile(x,[1,50,99]).tolist(),positive=int((x>0).sum()),
                contracting=int((x>3).sum()),contracting_mass_fraction=d[x>3].sum()/d.sum(),
                peak_density=d.max(),at_peak=x[d.argmax()],density_correlation=np.corrcoef(d,x)[0,1])


def measure(data,dx,hubble,near,valid,ref):
    d = data[0]
    np.testing.assert_allclose([d.mean(),d.max(),d.std()],[ref["mean"],ref["max"],ref["rms"]],rtol=2e-10)
    out = dict(dx_kpc=dx,H_kms_kpc=hubble)
    for step in STEPS:
        c = compression(data[1:],near,step,dx*hubble)
        assert np.isfinite(c[valid]).all()
        out[str(step)] = describe(c[valid],d[valid])
        if step==1:
            ok = np.isfinite(c)
            out["all_neighbours"] = describe(c[ok],d[ok])
    print(out["1"],flush=True)
    return out


def spectral(seed,xyz,near,valid,actual,h):
    j,k2,all_modes,_ = get_modes(seed)
    base = seed/"q/ics/level_012"
    mask,start = grid(base/"ic_refmap",99,omega_m=OM)
    def fields(cut):
        for g in all_modes["original"][1:]:
            c = waves(g,j,k2,cut)
            # Evaluate the original linear prediction on the same finest grid.
            f = np.empty(mask.shape)
            i = 0
            for slab in planes(c,start,mask.shape,12):
                f[i:i+len(slab)] = slab
                i += len(slab)
            assert i==len(f)
            yield rows(traced(mask,f,start,xyz))
            del f
    a,b = list(fields(8)),list(fields(32))
    quantized = [v.astype("<f4").astype(float) for v in b]
    out = {}
    for step in STEPS:
        y,lo,full,rounding = [compression(v,near,step,h)[valid] for v in (actual,a,b,quantized)]
        residual = y-full
        out[str(step)] = dict(measured_rms=rms(y),predicted_rms=rms(full),predicted_std=full.std(),
            residual_rms=rms(residual),residual_std=residual.std(),relative_distance=rms(residual)/rms(full),
            correlation=np.corrcoef(y,full)[0,1], sign_difference=int((np.sign(y)!=np.sign(full)).sum()),
            cut8_error_rms=rms(y-lo), added_band_rms=rms(full-lo), quantization_rms=rms(rounding-full))
    return out


def main(seed):
    check()
    prior = json.loads(Path("matched.json").read_text())
    parents = np.genfromtxt("parent_cells.csv.gz",delimiter=",",names=True)
    xyz = np.column_stack([parents[k] for k in ("ix","iy","iz")]).astype(int)
    xyz = xyz[~np.isin(parents["parent_id"],prior["excluded"])]
    assert len(xyz)==prior["common_parents"]==2014
    lookup,near = neighbor_map(xyz)
    valid = np.isfinite(compression([np.zeros((len(xyz),16,16,16))]*3,near,4,1.))
    rows_by_stage = [["initial",None,None]]+[s.split() for s in Path("snapshots.txt").read_text().splitlines()]
    data = dict(z=prior["redshift"],parents=len(xyz),total_cells=valid.size,centres=int(valid.sum()),epochs={})
    for stage,l,q in rows_by_stage:
        epoch = data["epochs"][stage] = {}
        for m,src,om in (("q",q,OM),("l",l,.315)):
            if src=="q_only":
                assert stage=="step621" and m=="l"
                continue
            print(stage,m,flush=True)
            if stage=="initial":
                fields,dx,hubble = initial(seed,m,xyz,om)
                if m=="q":
                    data["initial_prediction"] = spectral(seed,xyz,near,valid,fields[1:],dx*hubble)
            else:
                fields,dx,hubble = evolved(Path(src),m,stage,om,lookup,prior)
            epoch[m] = measure(fields,dx,hubble,near,valid,prior["common"][stage]["12"][m])
            del fields
    np.testing.assert_allclose(data["initial_prediction"]["1"]["measured_rms"],
                               data["epochs"]["initial"]["q"]["1"]["rms"],rtol=1e-12)
    Path("compression.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]))
