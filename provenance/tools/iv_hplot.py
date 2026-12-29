"""Compare periodic and spherical halo forces for the controlled field experiment."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MultipleLocator

plt.rcParams.update({"font.size":10, "font.family":"DejaVu Sans", "pdf.fonttype":42,
                     "axes.linewidth":.8, "axes.edgecolor":"#27364a", "axes.labelcolor":"#192838",
                     "xtick.direction":"in", "ytick.direction":"in", "xtick.top":True,
                     "ytick.right":True, "legend.frameon":False, "legend.fontsize":10})
blue,orange,green,grey = "#21579a","#ba4825","#117764","#556474"
with open("profiles.csv") as f:
    data = list(csv.DictReader(f))
summary = json.loads(Path("summary.json").read_text())
boxes = np.array([20,30,40,60,80])
series = {}
ratios = []
for box in boxes:
    block = [row for row in data if int(row["box_kpc"])==box]
    assert len(block)==7
    values = {k:np.array([float(row[k]) for row in block]) for k in block[0]}
    ref = values["bar"]/(-np.expm1(-np.sqrt(values["bar"]/1.2e-10)))
    result = {}
    for k in ("weak","jump","isolated","periodic"):
        d = np.log10(values[k]/ref)
        np.testing.assert_allclose(d[-3:].mean()-d[:3].mean(),summary[str(box)][k],atol=1.e-12)
        result[k] = d
    series[box] = result
    ratios.append(values["halo_ratio"][-1])
r = values["radius_kpc"]
ratio = values["isolated"]/values["jump"]
out = dict(min_ratio=ratio.min(), max_ratio=ratio.max(),
           mean_log_ratio=np.log10(ratio).mean(),
           mean_inner_log_ratio=np.log10(ratio[:3]).mean(),mean_outer_log_ratio=np.log10(ratio[-3:]).mean())
Path("level.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print(out)
fig = plt.figure(figsize=(8.6,4.55))
grid = fig.add_gridspec(2,2,width_ratios=(1.23,1),hspace=0,wspace=.30,left=.103,right=.983,
                       bottom=.14,top=.978)
a = fig.add_subplot(grid[:,0])
b = fig.add_subplot(grid[0,1])
c = fig.add_subplot(grid[1,1],sharex=b)
for ax in (a,b,c):
    ax.grid(axis="y",color="#dde4eb",lw=.6)
    ax.set_axisbelow(True)
for family,mark,color,label in [
        ("weak","o",blue,"QUMOND, weak field"),
        ("jump","s",orange,"QUMOND, strong field"),
        ("isolated","^",green,"Newtonian + spherical NFW")]:
    a.plot(r,series[80][family],marker=mark,color=color,lw=1.7,ms=5,label=label)
a.axhline(0,ls=":",lw=.9,color=grey)
a.set(xlim=(2.02,6.21), xlabel="Radius (kpc)", ylabel=r"$\log_{10}[g_{R}/F(g_{\rm bar})]$ (dex)")
a.xaxis.set_major_locator(MultipleLocator(1))
a.xaxis.set_minor_locator(MultipleLocator(.5))
a.text(.055,.952,"a   DDO 154 model, 80 kpc box",transform=a.transAxes,weight="bold",va="top")
a.legend(loc="lower left",borderaxespad=.75,handlelength=1.8)
a.set_ylim(-.44,.205)
b.plot(boxes,ratios,"o-",lw=1.6,ms=5,color=green)
b.axhline(1.,color=grey,lw=.8,ls=":")
b.set(ylabel=r"$g_{\rm halo}^{\rm per}/g_{\rm halo}^{\rm sph}$",ylim=(.68,1.12),yticks=[.7,.8,.9,1.])
b.text(.06,.94,"b   Halo force at 5.88 kpc",transform=b.transAxes,weight="bold",va="top")
b.tick_params(labelbottom=False)
c.axhline(0,lw=.9,color=grey,ls=":")
for k,marker,col,label in [("periodic","o",blue,"Periodic halo"),("isolated","^",green,"Spherical halo")]:
    c.plot(boxes,[summary[str(x)][k+"_minus_jump"] for x in boxes],marker=marker,ms=4.5,lw=1.55,
           color=col,label=label)
c.set(xlim=(16,84),xticks=boxes,ylim=(-.056,.038),yticks=[-.04,-.02,0,.02],
      xlabel="Box width (kpc)",ylabel=r"$D_{\rm NFW}-D_{\rm strong}$ (dex)")
c.text(.06,.94,"c   Outer minus inner residual",transform=c.transAxes,weight="bold",va="top")
c.legend(loc="lower right",handlelength=1.6,labelspacing=.3)
fig.savefig("comparison.pdf")
fig.savefig("comparison.png",dpi=180)
