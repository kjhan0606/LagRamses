"""Fixed comoving measurements in six evolved uniform gas controls."""
import csv
import gzip
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path.cwd()))
import h5py
import numpy as np
from lcdm_g434_trace_density import grid
from rar_zoom_source import CHILD, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC

N = 256
DX = 100/N
EPOCH = .02000715729523397
norm = np.linalg.norm


def initial(root, omega):
    fields = []
    for name in ("ic_deltab","ic_velbx","ic_velby","ic_velbz"):
        data, off = grid(root/"ic8"/name, 99, 8, box_mpc_h=100., omega_m=omega)
        assert data.shape==(N,)*3 and not off.any()
        fields.append(data.T.astype(float))
    fields[0] += 1
    for field in fields[1:]:
        field *= fields[0]
    return fields


def final(root, omega):
    path = root/"output_00001/data_00001.h5"
    info = json.loads((root/"summary.json").read_text())
    m = info["saved"]
    np.testing.assert_allclose([m["aexp"],info["aexp"]],EPOCH,rtol=1e-10,atol=0)
    np.testing.assert_allclose([m["boxlen_ini"],m["h0"],m["omega_m"],m["omega_b"]],
                               [100,67.36,omega,.0493017],rtol=2e-6)
    u = physical_units(path,m["aexp"],m["boxlen_ini"],m["h0"],m["omega_m"])
    kms = u.box_kpc*M_PER_KPC/u.time_seconds/1000
    with h5py.File(path) as f:
        amr = f["amr/level_8"]
        assert amr["son_flag"].size==N**3 and not np.any(amr["son_flag"][:])
        parent = grid_parent_coordinates(np.column_stack([amr[f"xg_{j}"][:] for j in (1,2,3)]),8)
        index = np.ravel_multi_index((parent[:,None,:]*2+CHILD).reshape(-1,3).T,(N,)*3)
        assert np.all(np.bincount(index,minlength=N**3)==1)
        fields = []
        for j in range(1,5):
            x = np.empty((N,)*3)
            x.ravel()[index] = f[f"hydro/level_8/uold_{j}"][:]
            fields.append(x)
        np.testing.assert_allclose(fields[0].mean(),m["gas_mass_code"],rtol=1e-11)
        fields[0] /= m["gas_mass_code"]
        for v in fields[1:]:
            v *= kms/m["gas_mass_code"]
        np.testing.assert_allclose(fields[0][tuple(np.array(info["sites_xyz"]).T)]-1,
                                   info["final"]["contrast"],rtol=1e-9,atol=1e-13)
        return fields


def kernel(key, width):
    with gzip.open(key+".csv.gz","rt") as f:
        x = np.array([[int(row["zoom_i"+a]) for a in "xyz"] for row in csv.DictReader(f)])
    assert np.all(np.ptp(x,axis=0)<128) and len(x)==len(np.unique(x,axis=0))
    # The three clouds supply only the shapes of the measuring volumes.
    # Each traced parent centre contributes equal volume, not its 25 Mpc/h gas mass.
    x = (x-x.mean(axis=0))*(25/256)*width
    q = x/DX
    low = np.floor(q).astype(int)
    frac = q-low
    offsets = (low[:,None,:]+CHILD).reshape(-1,3)
    values = np.prod(np.where(CHILD[None,:,:],frac[:,None,:],1-frac[:,None,:]),axis=2)
    np.testing.assert_allclose(values.sum(axis=1),1.,atol=1e-14)
    keys, inverse = np.unique(offsets,axis=0,return_inverse=True)
    design = np.column_stack([np.ones(len(x)),x])
    w = np.zeros((len(keys),4))
    np.add.at(w,inverse.ravel(),(values[:,:,None]*design[:,None,:]).reshape(-1,4)/len(x))
    # Trilinear interpolation must integrate every affine scalar exactly.
    np.testing.assert_allclose(w.T@np.column_stack([np.ones(len(keys)),keys*DX]),
                               design.T@design/len(x),rtol=1e-10,atol=1e-12)
    return keys,w


def spin(fields, points, window, a):
    keys,w = window
    out = []
    for start in range(0,len(points),128):
        idx = tuple(((points[start:start+128,None,:]+keys)%N).transpose(2,0,1))
        # Columns are mass, x, y and z moments. Rows are density and momentum.
        z = np.stack([v[idx]@w for v in fields],axis=1)
        assert np.all(z[:,0,0]>0)
        z /= z[:,0:1,0:1].copy()
        j = np.column_stack([z[:,3,2]-z[:,2,3], z[:,1,3]-z[:,3,1], z[:,2,1]-z[:,1,2]])
        out.append((j-np.cross(z[:,0,1:],z[:,1:,0]))*a*1000/.6736)
    return np.vstack(out)


def test(window):
    # Exact response to rigid rotation around z sampled about the periodic origin.
    keys,w = window
    pos = keys*DX
    u = np.column_stack([-pos[:,1],pos[:,0],np.zeros(len(keys))])
    measured = np.cross(w[:,1:],u).sum(axis=0)
    cov = w[:,1:].T@pos
    np.testing.assert_allclose(measured,[-cov[0,2],-cov[1,2],cov[0,0]+cov[1,1]],atol=1e-13)
    fields = [np.broadcast_to(float(i+1),(N,)*3) for i in range(4)]
    np.testing.assert_allclose(spin(fields,np.array([[0,255,20]]),window,.01),0,atol=1e-13)


def metrics(full,cut):
    def rms(z):
        return np.sqrt(np.mean(np.sum(z*z,axis=1)))
    f,s,d = rms(full),rms(cut),rms(full-cut)
    cos = np.sum(full*cut,axis=1)/norm(full,axis=1)/norm(cut,axis=1)
    theta = np.degrees(np.arccos(np.clip(cos,-1,1)))
    corr = np.mean(np.sum(full*cut,axis=1))/f/s
    np.testing.assert_allclose(d*d,f*f+s*s-2*f*s*corr,rtol=1e-8,atol=1e-18)
    return dict(full_rms=f,cut_rms=s,rms_shift=d,relative_shift=d/f,
                rms_ratio=s/f,correlation=corr,median_angle=np.median(theta))


def main():
    with open("catalog.tsv") as f:
        sample = sorted([r for r in csv.DictReader(f,delimiter="\t") if r["sample_signs"].startswith("random_")],
                        key=lambda r:int(r["source_index"]))
    assert [int(r["source_index"]) for r in sample]==list(range(8192))
    points = np.array([[int(row["i"+a]) for a in "xyz"] for row in sample])
    windows = {(k,s):kernel(k,s) for k in ("g434","g451","g470") for s in (1,2)}
    for window in windows.values():
        test(window)
    data = {}
    for case in ("full","cut"):
        for b in "qnl":
            root = Path(case,b)
            om = .315 if b=="l" else .0493017
            for label,read,a in (("initial",initial,.01),("final",final,EPOCH)):
                fields = read(root,om)
                assert fields[0].min()>0 and all(np.isfinite(v).all() for v in fields)
                np.testing.assert_allclose(fields[0].mean(),1,rtol=1e-8)
                for key,win in windows.items():
                    val = spin(fields,points,win,a)
                    if label=="initial" and b=="n":
                        np.testing.assert_array_equal(val,data[key,case,"q",label])
                    data[key,case,b,label] = val
                del fields
                print(case,b,label,flush=True)
    rows = []
    for key in windows:
        for label in ("initial","final","increment"):
            values = {}
            for case in ("full","cut"):
                for b in "qnl":
                    z = data[key,case,b,"final"]-data[key,case,b,"initial"] if label=="increment" else data[key,case,b,label]
                    values[case,b] = z
                values[case,"q-n"] = values[case,"q"]-values[case,"n"]
            for b in ("q","n","l","q-n"):
                if label=="initial" and b=="q-n":
                    continue
                z = metrics(values["full",b],values["cut",b])
                assert np.isfinite(list(z.values())).all()
                if b=="q-n" and label=="increment":
                    np.testing.assert_allclose(values["full",b],data[key,"full","q","final"]-data[key,"full","n","final"],atol=1e-12)
                rows.append(dict(shape=key[0],scale=key[1],epoch=label,model=b,**z))
                if label=="final":
                    print(*key,b,*(f"{v:.6g}" for v in z.values()))
    with open("evolution.csv","x",newline="") as f:
        writer = csv.DictWriter(f,rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    np.savez("sites.npz",points=points,**{"_".join(map(str,(*k,*args))):v for (k,*args),v in data.items()})


if __name__=="__main__":
    main()
