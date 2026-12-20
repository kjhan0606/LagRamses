"""Measure residual shape after the inner speed and the two endpoint speeds are matched."""
import sys
import csv
import json
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
sys.path.insert(0,".")
from kernels import check, flatten, G, write

check()
def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

data = np.load("discs.npz",allow_pickle=False)
grid = read("grid.csv")
resp = data["response"]
arc = data["arc"]
idx = np.searchsorted(data["angles"],arc)
u = np.log(arc/arc[0])/np.log(arc[-1]/arc[0])
stats,profiles,tests = [],[],0
for i,run in enumerate(("m12r_res7100","m12z_res4200")):
    host = json.loads(Path(f"host{i}.json").read_text())
    assert host["run"]==run
    raw = np.load(f"enclosed{i}.npz",allow_pickle=False)
    cyl = np.load(f"cyl{i}.npz",allow_pickle=False)
    ref = read(f"rings{i}.csv")
    clean = min(60.,host["min_coarse_kpc"])-.1
    cache = {}
    for item in grid:
        key = item["case"]
        n = int(item["n"])
        D,ml,gas = [float(item[k]) for k in ["D","ml","gas"]]
        r,bar,q,target = [data[v+key] for v in ("radius","vb2","vq2","target")]
        if D not in cache:
            assert max(r)<clean
            monopole = G*np.interp(r,raw["radius"],raw["mass"][1])/r
            delta = flatten(r,cyl["mass"],float(cyl["step"]),clean,.12)
            cache[D] = (r,{"sphere":monopole,"aligned":monopole+delta})
        np.testing.assert_array_equal(r,cache[D][0])
        offset = np.log10(host["Mstar90"]/float(item["mstar"]))
        for name,dark in cache[D][1].items():
            vel = resp@np.sqrt(bar+dark)
            assert np.isfinite(vel).all() and vel.min()>0
            old = [v for v in ref if v["model"]==name and
                   (float(v["D"]),float(v["ml"]),float(v["gas"]))==(D,ml,gas)]
            if old and n==512:
                np.testing.assert_array_equal(arc,[int(v["arc"]) for v in old])
                np.testing.assert_allclose(vel,[float(v["transferred"]) for v in old],rtol=0.,atol=1.e-8)
                np.testing.assert_allclose(target,[float(v["q"]) for v in old],rtol=0.,atol=1.e-8)
                tests+=len(vel)
            diff = target-vel
            anchor = target-vel*target[0]/vel[0]
            scale = target/vel
            tilt = np.log(scale[-1]/scale[0])/np.log(arc[-1]/arc[0])
            curved = target-vel*scale[0]**(1.-u)*scale[-1]**u
            np.testing.assert_allclose(curved[[0,-1]],0.,atol=1.e-10)
            np.testing.assert_allclose(curved,target-vel*scale[0]*(arc/arc[0])**tilt,atol=1.e-10)
            meta = dict(run=run,model=name,D=D,ml=ml,gas=gas,n=n,case=key,stellar_offset=offset)
            stats.append(dict(**meta,rms=np.sqrt(np.mean(diff**2)),inner=diff[0],outer=diff[-1],
                              outer_scaled=anchor[-1],slope=tilt,peak=np.max(np.abs(curved[1:-1])),
                              low=np.min(curved[1:-1]),high=np.max(curved[1:-1])))
            for a,qq,v,v1,v2 in zip(arc,target,vel,anchor,curved):
                profiles.append(dict(**meta,arc=a,q=qq,v=v,scaled=v1,curved=v2))
assert tests==64 and len(stats)==144 and len(profiles)==1152
write("profiles",profiles)
write("stats",stats)
summary = []
fig,axs = plt.subplots(2,2,figsize=(9.4,6.4),sharey="row",sharex=True,
                       gridspec_kw={"wspace":0,"hspace":0})
for j,D in enumerate((47.2,56.7)):
    for i,(run,color,ls) in enumerate([("m12r_res7100","#124d77","o-"),("m12z_res4200","#b44a16","s--")]):
        def use(t):
            return t["run"]==run and t["D"]==D and t["model"]=="aligned"
        fine = [t for t in stats if use(t) and t["n"]==512]
        coarse = [t for t in stats if use(t) and t["n"]==256]
        assert len(fine)==len(coarse)==9
        for a,b in zip(fine,coarse):
            assert (a["ml"],a["gas"])==(b["ml"],b["gas"])
        default, = [t for t in fine if t["ml"]==.5 and t["gas"]==1.]
        summary.append(dict(run=run,D=D,in_mass=sum(abs(t["stellar_offset"])<=.30 for t in fine),
            min_rms=min(t["rms"] for t in fine),max_rms=max(t["rms"] for t in fine),
            min_scaled=min(t["outer_scaled"] for t in fine),max_scaled=max(t["outer_scaled"] for t in fine),
            scaled_default=default["outer_scaled"],curve_default=default["peak"],
            min_curve=min(t["peak"] for t in fine),max_curve=max(t["peak"] for t in fine),
            min_interior=min(t["low"] for t in fine),max_interior=max(t["high"] for t in fine),
            grid_scaled=max(abs(a["outer_scaled"]-b["outer_scaled"]) for a,b in zip(fine,coarse)),
            grid_curve=max(abs(a["peak"]-b["peak"]) for a,b in zip(fine,coarse))))
        for k,metric in enumerate(("scaled","curved")):
            def extract(t):
                return [v[metric] for v in profiles if use(v) and v["case"]==t["case"]]
            y = np.array([extract(t) for t in fine])
            ax = axs[k,j]
            ax.fill_between(arc,y.min(axis=0),y.max(axis=0),color=color,alpha=.17,lw=0)
            ax.plot(arc,extract(default),ls,color=color,ms=4.5,lw=1.8,label=run[:4])
    for k in range(2):
        ax = axs[k,j]
        ax.set_xlim(38,70)
        ax.axhline(0,color=".45",lw=.8,zorder=0)
        ax.set_xticks([40,44,48,52,56,60,64,68])
        ax.tick_params(direction="in",top=True,right=True)
        metric = ("scaled","curved")[k]
        v = np.array([p[metric] for p in profiles if p["model"]=="aligned" and p["n"]==512])
        span = np.ptp(v)
        ax.set_ylim(v.min()-.14*span,v.max()+.49*span)
        ax.text(.04,.92,f"{D:g} Mpc",transform=ax.transAxes,va="top")
        if j==1 and k==0:
            ax.legend(loc="upper right",ncol=2,frameon=False,handlelength=1.8,columnspacing=1.2)
    axs[1,j].set_xlabel("Angular radius (arcsec)")
axs[0,0].set_ylabel("Inner speed matched (km/s)")
axs[1,0].set_ylabel("Both ends matched (km/s)")
fig.subplots_adjust(left=.095,right=.985,top=.97,bottom=.10)
for ext in ("pdf","png"):
    fig.savefig("shapes."+ext,dpi=140)
write("ranges",summary)
print("Matched",tests,"archived predictions")
print("M12_SHAPES_VERIFIED")
