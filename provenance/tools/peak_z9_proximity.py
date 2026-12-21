"""Detect spatial correspondence across two gas peak catalogues in one periodic box."""
import csv
from pathlib import Path
import json
import numpy as np
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

peaks = np.load("peaks/catalogue.npz",allow_pickle=False)
control = np.load("match/controls.npz",allow_pickle=False)
matches = json.loads(Path("match/summary.json").read_text())["z9q_l"]
q,l = (peaks[b+"_xyz"] for b in "ql")
assert len(q)==56 and len(l)==7649
for b in "ql":
    assert (np.diff(peaks[b+"_at_"+b][0,:,0])<=0).all()
shifts = np.vstack(([0,0,0],control["shifts"]))
assert len(np.unique(shifts,axis=0))==len(shifts)==512
rows = list(csv.DictReader(Path("match/z9q_l.csv").open()))
np.testing.assert_array_equal(q,[[int(row[k]) for k in "xyz"] for row in rows])
active = np.array([int(row["selected_left"])==1 for row in rows])
assert active.sum()==4
x = (q[None,:,:]+shifts[:,None,:])%256
fig,axs = plt.subplots(1,2,figsize=(8,3.45),sharey=True,gridspec_kw={"wspace":0})
fig.subplots_adjust(left=.096,right=.985,bottom=.185,top=.985)
result = {}
for i,n in enumerate((len(l),len(q))):
    tree = cKDTree(l[:n],boxsize=256)
    dist = tree.query(x)[0]
    if i==0:
        np.testing.assert_allclose(dist[0],[float(r["d_cells"]) for r in rows])
        for j,r in enumerate((2,4,8)):
            np.testing.assert_array_equal((dist[1:]<=r).sum(1),control["z9q_l"][:,j,0])
            assert (dist[0]<=r).sum()==matches["radii"][str(r)]["near"]["count"]
    # Each control is a translation of all 56 sites. Keep all separations within a catalogue.
    med = np.median(dist,axis=1)
    result[n] = dict(real_median=float(med[0]),controls=np.quantile(med[1:],[.025,.5,.975]).tolist(),
                     at_most_observed=int(np.sum(med[1:]<=med[0])),
                     selected_distances=dist[0,active].tolist(),
                     at_four=int((dist[0]<=4).sum()),mean_at_four=float((dist[1:]<=4).sum(1).mean()))
    a = axs[i]
    upper = [17,84][i]
    grid = np.linspace(0,upper,401)
    cdf = np.array([np.searchsorted(np.sort(d),grid,side="right")/len(q) for d in dist])
    lo,central,hi = np.quantile(cdf[1:],[.025,.50,.975],axis=0)
    a.fill_between(grid,lo,hi,color="#c1d3df",label="95% of shifts")
    a.plot(grid,central,color="#234e6f",lw=1.4,ls="--",label="Median of shifts")
    a.step(np.r_[0,np.sort(dist[0]),max(upper,dist[0].max())],np.r_[0,np.arange(1,len(q)+1)/len(q),1],
           where="post",lw=1.7,color="#a73b20",label="Original positions")
    a.set(xlim=(0,upper),ylim=(0,1.16),xlabel="Nearest distance (cells)")
    a.tick_params(direction="in",right=True,top=True)
    a.text(.045,.945,["All 7,649 ΛCDM peaks","Top 56 ΛCDM peaks"][i],
           transform=a.transAxes,va="top",fontsize=10)
    if i:
        a.legend(loc="lower right",frameon=False,fontsize=9,handlelength=1.8)
axs[0].set_ylabel("Fraction of QUMOND peaks")
for ext in ("pdf","png"):
    fig.savefig("separation."+ext,dpi=165)
print(json.dumps(result,indent=2,allow_nan=False))
