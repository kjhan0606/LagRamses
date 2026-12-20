"""Compare QUMOND minus baryonic Newtonian gravity, including both applied impulses."""
from pathlib import Path
import csv
import json
import numpy as np


def rms(v):
    return float(np.sqrt(np.mean(v**2)))


with open("terms.csv") as f:
    terms = list(csv.DictReader(f))
assert len(terms)==96
by_name = {}
geometry = {}
max_error = {}
for model in ("newton", "qumond"):
    model_rows = [row for row in terms if row["model"]==model]
    a = {key:np.array([float(row[key]) for row in model_rows]).reshape(8,6)
         for key in model_rows[0] if key!="model"}
    np.testing.assert_array_equal(a["step"], np.broadcast_to(np.arange(8)[:,None],(8,6)))
    np.testing.assert_array_equal(a["ring"], np.broadcast_to(np.arange(1,7),(8,6)))
    d = Path("pair")/model
    cfg = np.loadtxt(d/"rar_windows.in")
    w = np.loadtxt(d/"windows.txt",usecols=range(1,20))
    impulse = np.zeros((8,6))
    geometry[model] = []
    for step in range(8):
        both = [w[(w[:,0]==step)&(w[:,1]==phase)] for phase in (0,1)]
        dt = both[1][0,3]-both[0][0,3]
        pub = 1+sum(1+int(k!=3)+1 for k in range(step))
        mesh = []
        for rank in range(1,5):
            tag = f"rank{rank:05d}"
            field = np.loadtxt(d/f"composite_epoch_{pub:05d}_{tag}_leaf.tsv",ndmin=2)
            data = np.loadtxt(d/f"gravity_kicks_{step:05d}_{tag}.tsv",ndmin=2)
            field = field[np.argsort(field[:,0])]
            mesh.append(field[:,1:6])
            for phase,window in enumerate(both):
                kick = data[data[:,0]==phase]
                kick = kick[np.argsort(kick[:,1])]
                np.testing.assert_array_equal(kick[:,1:3],field[:,:2])
                np.testing.assert_allclose(kick[:,5],dt/2,rtol=1.e-11)
                change = kick[:,13:16]-kick[:,9:12]
                np.testing.assert_allclose(change,kick[:,3:4]*kick[:,5:6]*kick[:,6:9],
                                           rtol=1.e-8,atol=1.e-15)
                x = field[:,2:5]-cfg[1:4]-(window[0,3]-cfg[0])*cfg[4:7]
                x -= np.rint(x)
                z = x@cfg[7:10]
                x -= z[:,None]*cfg[7:10]
                r = np.linalg.norm(x,axis=1)
                # Weight each half impulse at its own epoch, before the mesh changes.
                proj = -np.sum(change*x,axis=1)*field[:,5]**3
                height = np.maximum(0.,1-(z/cfg[11])**2)**3
                radial = np.maximum(0.,1-((r[:,None]-cfg[12:])/cfg[10])**2)**3
                impulse[step] += (proj*height)@radial/(dt*a["mass"][step])
        grid = np.vstack(mesh)
        geometry[model].append(grid[np.lexsort(grid.T)])
    np.testing.assert_allclose(impulse,a["direct"],rtol=1.e-8,atol=1.e-14)
    max_error[model] = float(np.max(np.abs(impulse-a["direct"])))
    a["impulse"] = impulse
    by_name[model] = a
for k in ("a0","a1","r","step","ring"):
    np.testing.assert_array_equal(by_name["qumond"][k],by_name["newton"][k])
for mesh1,mesh2 in zip(geometry["newton"],geometry["qumond"],strict=True):
    np.testing.assert_array_equal(mesh1,mesh2)
delta = {k:by_name["qumond"][k]-by_name["newton"][k]
         for k in ("direct","impulse","time","steady","residual","remap","sources","uncorrected")}
delta["reconstructed"] = delta["time"]+delta["steady"]
np.testing.assert_allclose(delta["residual"],delta["reconstructed"]-delta["direct"],atol=1.e-17)
np.testing.assert_allclose(delta["uncorrected"],delta["residual"]-delta["remap"]-delta["sources"],atol=1.e-17)
def stats(s):
    x, y = delta["direct"][s], delta["reconstructed"][s]
    return dict(rms={k:rms(v[s]) for k,v in delta.items()},
                relative=rms(y-x)/rms(x),naive_relative=rms(delta["uncorrected"][s])/rms(x),
                sign_matches=int((x*y>0).sum()),count=int(x.size),
                slope_through_origin=float(np.sum(x*y)/np.sum(x*x)))
report = dict(max_impulse_error=max_error,all=stats(slice(None)),
              steps=[stats(i) for i in range(8)],same_grid=True)
Path("contrast.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
with open("contrast.csv","x",newline="") as f:
    writer = csv.writer(f,lineterminator="\n")
    writer.writerow(["step","ring","r",*delta])
    for i in range(8):
        for j in range(6):
            writer.writerow([i,j+1,a["r"][i,j],*(v[i,j] for v in delta.values())])
print("ANNULI_CONTRAST_VERIFIED")
