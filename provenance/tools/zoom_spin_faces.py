"""Apply the archived minmod/HLLC flux limiter to the same measured windows."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
sys.path.insert(0,str(Path.cwd()))
import h5py
import numpy as np
from zoom_spin_torque import (N, EPOCH, MYR, M_PER_KPC, physical_units, grid_parent_coordinates,
                              kernel, CHILD, derivative, spin, norm, rms, dot)

def layout(points):
    stencils = {}
    for tag in ("g434","g451","g470"):
        offsets,w = kernel(tag,1)
        cells = (points[:,None,:]+offsets)%N
        parent = np.ravel_multi_index((cells//2).transpose(2,0,1),(128,)*3)
        stencils[tag] = (parent, (cells%2)@[1,2,4],w)
    p = np.unique(np.concatenate([x[0].ravel() for x in stencils.values()]))
    origins = 2*np.column_stack(np.unravel_index(p,(128,)*3))
    offsets = np.indices((6,)*3).reshape(3,-1)[::-1].T-2
    flat = np.zeros((len(p),216),dtype=np.int32)
    for i in range(3):
        flat *= N
        flat += ((origins[:,i,None]+offsets[:,i])%N).astype(np.int32)
    selected,ix = np.unique(flat,return_inverse=True)
    ix = ix.reshape(flat.shape).astype(np.int32)
    central = np.ravel_multi_index((CHILD[:,::-1]+2).T,(6,)*3)
    assert np.array_equal(flat[:,central],np.ravel_multi_index(
        (origins[:,None,:]+CHILD).transpose(2,0,1),(N,)*3))
    windows = {s:(8*np.searchsorted(p,a)+b,w) for s,(a,b,w) in stencils.items()}
    return selected,ix,central,windows


def probe(data,ix):
    # One bounded transient file per case, using only the required stencils.
    with tempfile.TemporaryDirectory(dir=".") as d:
        with open(Path(d,"states.bin"),"xb") as out:
            np.asarray([len(ix),len(data)],"<i4").tofile(out)
            (ix+1).astype("<i4").tofile(out)
            data.astype("<f8",copy=False).tofile(out)
        result = subprocess.run([str(Path("probe").resolve())],cwd=d,check=True,
                                text=True,stdout=subprocess.PIPE)
        du = np.fromfile(Path(d,"changes.bin"),"<f8").reshape(2,8*len(ix),4)
    assert np.isfinite(du).all()
    lines = [line.split() for line in result.stdout.splitlines() if line.startswith("PEAK_LIMIT")]
    assert len(lines)==2 and all(int(row[3])==len(ix) for row in lines)
    return du,lines


def read(root,selected):
    path = root/"output_00001/data_00001.h5"
    meta = json.loads((root/"summary.json").read_text())["saved"]
    u = physical_units(path,meta["aexp"],meta["boxlen_ini"],meta["h0"],meta["omega_m"])
    np.testing.assert_allclose(meta["aexp"],EPOCH,rtol=1e-10,atol=0)
    unit = EPOCH*1000/.6736*(u.box_kpc*M_PER_KPC/u.time_seconds/1000)
    with h5py.File(path) as h:
        a = h["amr/level_8"]
        assert not a["son_flag"][:].any()
        parent = grid_parent_coordinates(np.column_stack([a[f"xg_{i}"][:] for i in (1,2,3)]),8)
        flat = np.ravel_multi_index((2*parent[:,None,:]+CHILD).reshape(-1,3).T,(N,)*3)
        assert np.all(np.bincount(flat,minlength=N**3)==1)
        rev = np.empty(len(flat),dtype=np.int32)
        rev[flat] = np.arange(len(flat))
        active = rev[selected]
        data = np.empty((len(selected),21))
        for i in range(18):
            data[:,i] = h[f"hydro/level_8/uold_{i+1}"][:][active]
        for i in range(3):
            data[:,i+18] = h[f"gravity/level_8/f_{i+1}"][:][active]
    assert np.isfinite(data).all() and data[:,0].min()>0 and data[:,5:18].min()>=0
    return data,unit,MYR/u.time_seconds


def run(case,model,layout,ref):
    selected,ix,central,windows = layout
    data,unit,clock = read(Path(case,model),selected)
    du,logs = probe(data,ix)
    cells = data[ix[:,central].ravel()]
    del data
    state = cells[:,:4]
    force = cells[:,18:]
    def kick(s):
        return np.column_stack([np.zeros(len(s)),s[:,0,None]*force])
    for key,(indices,w) in windows.items():
        def moment(z):
            return z[indices].transpose(0,2,1)@w
        raw = moment(state)
        g = moment(kick(state))
        j = spin(raw)*unit
        torque = derivative(raw,g)*unit*clock
        tag = f"{case}_{model}_{key}_"
        np.testing.assert_allclose(j,ref[tag+"j"][:len(j)],atol=1e-10,rtol=1e-10)
        np.testing.assert_allclose(torque,ref[tag+"gravity"][:len(j)],atol=1e-12,rtol=1e-10)
        hydro = ref[tag+"adv4"][:len(j)]+ref[tag+"p4"][:len(j)]
        for i in (0,1):
            dt = .0425/(2**i)
            first = raw+.5*dt*g
            after = first+moment(du[i])
            assert (state[:,0]+du[i,:,0]).min()>0
            last = after+.5*dt*moment(kick(state+du[i]))
            conv = unit*clock/dt
            adv = (spin(after)-spin(first))*conv
            grav = ((spin(first)-spin(raw))+(spin(last)-spin(after)))*conv
            np.testing.assert_allclose((spin(last)-spin(raw))*conv,adv+grav,rtol=1e-10,atol=1e-12)
            row = dict(case=case,model=model,shape=key,dt=dt,sites=len(j),grids=len(ix),
                       limited_count=int(logs[i][4]),max_cfl=float(logs[i][5]),gravity=rms(grav),
                       face_flux=rms(adv),ratio=rms(adv)/rms(grav),gravity_proj=dot(j,grav),
                       face_proj=dot(j,adv),central_proj=dot(j,hydro),
                       flux_minus_central_over_gravity=rms(adv-hydro)/rms(grav),
                       kick_change=rms(grav-torque)/rms(torque))
            if not i:
                print(case,model,key,*[f"{row[x]:.6g}" for x in
                      ("ratio","gravity_proj","face_proj","central_proj","flux_minus_central_over_gravity")],flush=True)
            yield row


if __name__=="__main__":
    uniform = np.zeros((1,21))
    uniform[0,0]=1.
    uniform[0,4]=1e-10
    du,_ = probe(uniform,np.zeros((2,216),dtype=np.int32))
    assert not du.any()
    with np.load("sites.npz",allow_pickle=False) as f:
        geo = layout(f["points"][:512])
    print("samples,octs",len(geo[0]),len(geo[1]),flush=True)
    with np.load("rates.npz",allow_pickle=False) as ref:
        results = [row for case in ("full","cut") for b in "qn" for row in run(case,b,geo,ref)]
    with open("face.csv","x",newline="") as f:
        writer = csv.DictWriter(f,results[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
