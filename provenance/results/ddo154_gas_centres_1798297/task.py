"""Resolve the change of each paired contrast into the centre and neighbouring rings."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

data = np.genfromtxt("parent/forces.csv", names=True, delimiter=",")
report = json.loads(Path("parent/summary.json").read_text())
fig, axes = plt.subplots(2,1,figsize=(7.1,4.6),sharex=True,sharey=True,gridspec_kw={"hspace":0})
fig.subplots_adjust(left=.125,bottom=.12,right=.986,top=.98)
centres = np.array([150,180,240,270])
measurement = []
for case in report["checks"]:
    h = case["height"]
    y = data[(data["mesh"]==case["mesh"]) & (data["box"]==case["box"]) & (data["height"]==h)]
    a = y["arcsec"]
    np.testing.assert_array_equal(a,np.arange(60,391,30))
    anchors = np.isin(a,centres)
    gap = y["delta_q"] - y["delta_b"]
    i,j = np.array([3,4]), np.array([6,7])
    mid = gap[j]-gap[i]
    sides = .5*((gap[i-1]+gap[i+1])-(gap[j-1]+gap[j+1]))
    np.testing.assert_allclose(mid+sides,case["response_gap"],rtol=0,atol=1e-13)
    assert np.max(abs(y["delta_b"][anchors]))<1e-12
    measurement.append(dict(height=h,mesh=case["mesh"],box=case["box"],
       max_abs_fraction_Q=float(max(abs(y["delta_q"][anchors]/y["qumond"][anchors]))),
       centre=mid.tolist(),neighbours=sides.tolist(),total=(mid+sides).tolist(),
       max_centre_over_total=float(max(abs(mid/(mid+sides))))))
    if case["box"]!=64 or case["mesh"]!=1024:
        continue
    ax = axes[int(h>.2)]
    for x in centres:
        ax.axvspan(x-6,x+6,color="#e8e9ed",ec="none",zorder=0)
    ax.axhline(0,color=".55",lw=.7)
    for name,key,c,m in [(r"QUMOND","delta_q","#106295","o"),(r"Newtonian baryons","delta_b","#ba5217","s")]:
        ax.plot(a,y[key],color=c,marker=m,lw=1.3,ms=4,label=name,markerfacecolor="white")
    ax.text(.975,.91,rf"DDO 154    $h_{{\rm gas}}={h:.2f}$ kpc",ha="right",va="top",transform=ax.transAxes,fontsize=10)
    ax.set_xlim(48,402)
    ax.set_ylim(-.295,.545)
    ax.set_yticks([-.2,0,.2,.4])
    ax.tick_params(direction="in",top=True,right=True,labelsize=10)
axes[0].legend(frameon=False,bbox_to_anchor=(.995,.77),loc="upper right",fontsize=10)
axes[-1].set_xticks(a)
axes[-1].set_xlabel("Radius (arcsec)",fontsize=10)
fig.supylabel(r"$g_{\rm original}-g_{\rm smooth}$  ($10^{-12}$ m s$^{-2}$)",x=.012,fontsize=10)
for fmt in ("png","pdf"):
    fig.savefig("response."+fmt,dpi=170)
print(json.dumps(measurement,indent=2,allow_nan=False))
