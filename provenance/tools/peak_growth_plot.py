"""Velocity response in comoving cubes selected in the two parent simulations."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np

sites = [json.loads(Path(f"{s}.json").read_text()) for s in "ql"]
assert [r["original_xyz"] for r in sites]==[[244,168,81],[210,232,191]]
assert all(r["samples"]==8650752 for r in sites)
keys = ["bulk", "isotropic", "shear", "rotation", "remainder"]
labels = ["Bulk motion", "Isotropic flow", "Shear", "Rotation", "Residual"]
points = []
for site in sites:
    points.append([[site[e]["l14"]["components"][k]["response_ms"] for k in keys]
                   for e in ("early","late")])
values = np.array(points)
assert np.isfinite(values).all() and np.all(values>0)
lo,hi = int(np.floor(np.log10(values.min())-.15)), int(np.ceil(np.log10(values.max())+.15))
plt.rcParams.update({"font.size":10, "axes.linewidth":.7, "xtick.direction":"in", "ytick.direction":"in",
                     "xtick.top":True, "ytick.right":True, "font.family":"DejaVu Sans"})
fig,axes = plt.subplots(1,2,figsize=(7.3,3.55))
fig.subplots_adjust(left=.17,right=.972,top=.96,bottom=.19,wspace=0)
for i,(ax,arr,title) in enumerate(zip(axes,values,("QUMOND selection",r"$\Lambda$CDM selection"))):
    ax.set_xscale("log")
    ax.set_xlim(float(10**lo),float(10**hi))
    ax.set_ylim(-1.8,5.25)
    y = np.arange(4,-1,-1)
    ax.set_yticks(y, labels if i==0 else [])
    ticks = 10.**np.arange(lo+1,hi,max(1,int(np.ceil((hi-lo-1)/5))))
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:f"{v:g}"))
    ax.grid(axis="x",which="major",color=".9",lw=.65)
    ax.set_axisbelow(True)
    ax.text(.05,.955,title,va="top",transform=ax.transAxes)
    ax.hlines(y,arr[0],arr[1],color=".65",lw=1.25,zorder=2)
    for vals,epoch,c,m in zip(arr,("early","late"),("#157082","#b44b14"),("o","D")):
        z = sites[i][epoch]["z"]
        ax.scatter(vals,y,marker=m,s=32,c=c,label=f"$z={z:.2f}$",zorder=4)
    ax.legend(loc="lower center",frameon=False,ncol=2,handletextpad=.25,columnspacing=.7,
              borderaxespad=.25,fontsize=10)
fig.text(.57,.035,r"Rms velocity difference between QUMOND and Newtonian baryons (m s$^{-1}$)",
         ha="center")
for suffix in ("pdf","png"):
    fig.savefig("response."+suffix,dpi=180)
summaries = {}
for site, rows, name in zip(sites,values,("q_PP","l_PP")):
    full = np.linalg.norm(rows,axis=1)
    internal = np.linalg.norm(rows[:,1:],axis=1)
    smooth = np.array([site[e]["l11"]["full"]["velocity_kms"]["q_minus_n"]*1000
                       for e in ("early","late")])
    for i,epoch in enumerate(("early","late")):
        stats = site[epoch]["l14"]
        np.testing.assert_allclose([full[i],internal[i]],
            [1000*stats[group]["velocity_kms"]["q_minus_n"] for group in ("full","within")],
            rtol=1.e-10,atol=0)
    summaries[name] = dict(growth=full[1]/full[0],within_growth=internal[1]/internal[0],
                          between_percent=(100*(rows[:,0]/full)**2).tolist(),
                          residual_percent_of_internal=(100*(rows[:,-1]/internal)**2).tolist(),
                          smoothing_change_percent=(100*(smooth/full-1)).tolist())
print(json.dumps(dict(rows=keys,sites=["q_PP","l_PP"],epochs=["early","late"],rms_ms=points,
                      summary=summaries),
                 allow_nan=False,indent=2))
