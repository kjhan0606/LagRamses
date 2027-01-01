"""Principal rates of proper separation on the common G451 mesh."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_compression import initial, neighbor_map, shifted, STEPS, OM
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC
from zoom_paired_ages import read_info


def read(path):
    return json.loads(Path(path).read_text())


def restrict(path,model,lookup,n):
    state = read(path.parents[1]/"summary.json")
    assert state["model"]==("newton_baryons" if model=="n" else model)
    assert state["checkpoint_bytes"]==path.stat().st_size
    info = read_info(path.with_name("info_"+path.stem[-5:]+".txt"))
    totals = np.zeros((5,n*4096))
    with h5py.File(path) as f:
        hdr = f["header"].attrs
        a,h0,box,om,ob = [hdr[k].item() for k in ("aexp","h0","boxlen_ini","omega_m","omega_b")]
        np.testing.assert_allclose([h0,box,om,ob],[67.36,25.,.315 if model=="l" else OM,OM],rtol=1.e-6)
        np.testing.assert_allclose([a,h0,om,a],[info["aexp"],info["H0"],info["omega_m"],state["aexp"]],rtol=1.e-12)
        assert hdr["nstep_coarse"].item()==info["nstep_coarse"]==state["step"]
        if model in ("n","q"):
            assert hdr["qumond_force_enabled"].item()==int(model=="q")
        units = physical_units(path,a,box,h0,om)
        for level in range(12,hdr["nlevelmax"].item()+1):
            key = f"level_{level}"
            if key not in f["amr"]:
                continue
            mesh = f["amr"][key]
            for i in range(0,len(mesh["xg_1"]),32768):
                sl = slice(8*i,8*(i+32768))
                leaf = np.flatnonzero(mesh["son_flag"][sl]==0)
                if not len(leaf):
                    continue
                xyz = np.column_stack([mesh[f"xg_{j}"][i:i+32768] for j in (1,2,3)])
                pos = (2*grid_parent_coordinates(xyz,level)[leaf//8]+CHILD_BITS[leaf%8])>>(level-12)
                parent = lookup[tuple((pos>>4).T)]
                keep = parent>=0
                if not keep.any():
                    continue
                x,y,z = (pos[keep]%16).T
                loc = 4096*parent[keep]+256*z+16*y+x
                ids = leaf[keep]
                weight = 8.**(12-level)
                np.add.at(totals[0],loc,weight)
                for j in (1,2,3,4):
                    values = f["hydro"][key][f"uold_{j}"][sl][ids]
                    np.add.at(totals[j],loc,values*weight)
    assert np.isfinite(totals).all() and np.isin(totals[0],[0.,1.]).all()
    present = totals[0]==1
    assert (totals[1,present]>0).all()
    totals[:,~present] = np.nan
    velocity = units.box_kpc*M_PER_KPC/units.time_seconds/1000
    np.testing.assert_allclose(velocity,100*box/a,rtol=1.e-12)
    totals[2:] *= velocity
    totals[2:] /= totals[1]
    totals[1] *= om/ob
    h = h0*np.sqrt(om/a**3+info["omega_k"]/a**2+info["omega_l"])/1000
    # The reader's 3.08e24 cm/Mpc cancels in velocity. Use nominal
    # comoving box length for H dx, with the earlier convention checked below.
    dx = box*1000*a/(h0/100)/4096
    return dict(a=a,dx=dx,old_dx=units.box_kpc/4096,h=h,
                gas=totals[1:].reshape(4,n,16,16,16),missing=int((~present).sum()))


def usable(rho,near):
    ok = np.isfinite(rho)
    for step in STEPS:
        for axis,(minus,plus) in enumerate(near):
            ok &= np.isfinite(shifted(rho,axis,minus,-step))
            ok &= np.isfinite(shifted(rho,axis,plus,step))
    return ok


def principal(v,near,step,h,valid,*,with_curl=False):
    # H dx is a velocity. Symmetrizing eliminates rigid rotations.
    tensor = np.zeros((valid.sum(),3,3))
    if with_curl:
        curl = np.zeros((len(tensor),3))
    for i in range(3):
        for j,(minus,plus) in enumerate(near):
            dv = shifted(v[i],j,plus,step)-shifted(v[i],j,minus,-step)
            part = dv[valid]/(4*step*h)
            if with_curl and i != j:
                # d_j v_i enters curl with Levi-Civita sign epsilon_{kji}.
                curl[:,3-i-j] += (2 if (i-j)%3 == 1 else -2)*part
            tensor[:,i,j] += part
            tensor[:,j,i] += part
    trace = np.trace(tensor,axis1=1,axis2=2)
    eig = np.empty((len(trace),3))
    for start in range(0,len(trace),200000):
        s = slice(start,start+200000)
        eig[s] = np.linalg.eigvalsh(tensor[s])
    np.testing.assert_allclose(eig.sum(axis=1),trace,rtol=1.e-11,atol=1.e-12)
    if with_curl:
        return eig+1.,-trace,curl
    return eig+1.,-trace


def test():
    parents = np.indices((2,2,2)).reshape(3,-1).T
    _,near = neighbor_map(parents)
    z,y,x = np.indices((16,)*3,dtype=float)
    xyz = np.array([p+16*parents[:,i,None,None,None] for i,p in enumerate((x,y,z))])
    ok = usable(xyz[0],near)
    assert ok.sum()==24**3
    # Off-diagonal shear gives one contracting axis even at positive divergence.
    for mat,expected in (([[0,-5,0],[5,0,0],[0,0,0]],[1,1,1]),
                         ([[0,4,0],[0,0,0],[0,0,0]],[-1,1,3]),
                         (np.diag([-3,-2,-1.5]),[-2,-1,-.5])):
        flow = np.einsum("ij,j...->i...",mat,xyz)+13
        for step in STEPS:
            e,c = principal(flow,near,step,1.,ok)
            np.testing.assert_allclose(e,np.broadcast_to(expected,e.shape),atol=1.e-12)
            np.testing.assert_allclose(c,3-sum(expected),atol=1.e-12)
    print("PASS affine flows, pure rotation, shear, collapse, parent crossings",flush=True)


def measure(row,near,valid,ref):
    density = row["gas"][0][valid]
    assert density.size and np.isfinite(density).all() and density.min()>0
    out = {k:v for k,v in row.items() if k!="gas"}
    out["mean_density"] = float(density.mean())
    out["scales"] = {}
    masks = []
    for step in STEPS:
        e,c = principal(row["gas"][1:],near,step,row["dx"]*row["h"],valid)
        if ref and len(c)==ref[str(step)]["cells"]:
            old = c*(row["dx"]/row["old_dx"])
            np.testing.assert_allclose([old.min(),old.max(),old.mean(),np.sqrt(old@old/len(old))],
                [ref[str(step)][k] for k in ("minimum","maximum","mean","rms")],rtol=2.e-9,atol=2.e-13)
            np.testing.assert_allclose(density.max(),ref[str(step)]["peak_density"],rtol=1.e-10)
            out["matched_reference"] = True
        count = (e<0).sum(axis=1)
        axes = np.bincount(count,minlength=4)
        masses = np.bincount(count,weights=density,minlength=4)/density.sum()
        assert axes.sum()==len(c) and np.isclose(masses.sum(),1.)
        masks.append(np.column_stack([count>=1,count>=2,count==3,c>3,e[:,0]<1]))
        out["scales"][str(step)] = dict(counts=axes.tolist(),mass_fractions=masses.tolist(),
            volume_contracting=int((c>3).sum()),min_rates=e.min(axis=0).tolist(),
            min_trace=3-c.max(), slowest_percentiles=np.percentile(e[:,0],[.1,1,50,99]).tolist(),
            mass_weighted_rates=(density@e/density.sum()).tolist(),
            mass_fraction_slow_axis=float(density[e[:,0]<1].sum()/density.sum()))
    joint = np.logical_and.reduce(masks)
    out["at_all_scales"] = dict(cells=joint.sum(axis=0).tolist(),
                                mass_fractions=(density@joint/density.sum()).tolist())
    return out


def run(seed):
    test()
    parents = np.genfromtxt("parent_cells.csv.gz",delimiter=",",names=True)
    prior = read("matched.json")
    xyz = np.column_stack([parents[k] for k in ("ix","iy","iz")]).astype(int)
    xyz = xyz[~np.isin(parents["parent_id"],prior["excluded"])]
    assert len(xyz)==prior["common_parents"]==2014
    lookup,near = neighbor_map(xyz)
    baseline = read("compression.json")
    results = {}
    for line in Path("pairs.txt").read_text().splitlines():
        stage,left,right = line.split()
        if stage == "z39" and left != "q_only" and "g451_z39_l_1804895/" in left:
            raise ValueError("Rejected thermal history in the obsolete G451 z39 input")
        fields = {}
        valid = None
        for m,file in (("n" if stage=="control" else "l",left),("q",right)):
            if file=="q_only":
                continue
            if file=="initial":
                data,dx,h = initial(seed,m,xyz,.315 if m=="l" else OM)
                row = dict(gas=np.array(data),dx=dx,h=h,old_dx=dx,a=.01,missing=0)
                del data
            else:
                row = restrict(Path(file),m,lookup,len(xyz))
            fields[m] = row
            ok = usable(row["gas"][0],near)
            valid = ok if valid is None else valid & ok
        a = fields["q"]["a"]
        for row in fields.values():
            np.testing.assert_allclose(a,row["a"],rtol=1.e-10,atol=0)
        previous = "epoch" if stage=="control" else stage
        if previous in baseline["z"]:
            np.testing.assert_allclose(1/a-1,baseline["z"][previous],rtol=1.e-10)
        if sys.argv[2]=="history":
            assert valid.sum()==baseline["centres"]
        sample = dict(z=1/a-1,centres=int(valid.sum()),source_cells=valid.size)
        for m,row in fields.items():
            reference = baseline["epochs"].get(previous,{}).get(m)
            sample[m] = measure(row,near,valid,reference)
            print(stage,m,sample["centres"],sample[m]["scales"]["1"]["min_rates"],
                  sample[m]["at_all_scales"]["cells"],flush=True)
        results[stage] = sample
        del row,fields
    Path("rates.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run(Path(sys.argv[1]))
