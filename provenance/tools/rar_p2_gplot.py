"""Signed versus positive intensity and radial response of annular dipoles."""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0,".")
from fixed import read, write
from radial import setup

sites = read("sites")
entry, = [t for t in read("rings") if t["name"]==sites[6]["name"]]
assert entry["name"].startswith("WALLABY J130235")
strength, = {float(t["strength"]) for t in read("selection") if t["name"]==entry["name"]}
field,data,design,r,view,rms,dv = setup(entry,strength)
unit = field["convolve_emission"](np.ones_like(view))
sky = field["convolve_emission"](view)
image = data["image"]*float(sites[6]["scale"])
rows = []
for j,w in enumerate(field["weights"]):
    s = w!=0
    weight = w[s]*sky[s]/unit[s]/design[j,0]
    obs = image[s]
    positive = np.maximum(obs,0)
    gain = positive@weight
    row, = [a for a in read("response") if a["index"]=="6" and int(a["ring"])==j]
    np.testing.assert_allclose(gain,float(row["gain"]),atol=1.e-10)
    rows.append(dict(ring=j,pixels=len(obs),negative=(obs<0).sum(),
                abs_negative_fraction=(positive-obs).sum()/positive.sum(),
                gain=gain,signed=obs@weight,change=(positive-obs)@weight,
                monopole_change=(positive-obs)@w[s]))
assert sum(r["negative"] for r in rows)==24
write("negative",rows)

plt.rcParams.update({"font.size":10,"axes.linewidth":.7,"pdf.fonttype":42})
fig,axes = plt.subplots(2,4,figsize=(9.2,4.5),sharex=True,sharey=True,
                         gridspec_kw={"hspace":0,"wspace":0})
fig.subplots_adjust(left=.086,bottom=.16,right=.988,top=.98)
for i,(site,ax) in enumerate(zip(sites,axes.flat)):
    t = [a for a in read("response") if int(a["index"])==i]
    y,trend = [np.asarray([float(a[k]) for a in t]) for k in ("gain","fitted")]
    x = np.arange(len(y))+.5
    assert np.min(y)>.33 and np.max(y)<1.63
    np.testing.assert_allclose(trend,np.polyval(np.polyfit(x,y,1),x))
    ax.axhline(1,color=".55",lw=.8,ls=":")
    ax.plot(x,trend,ls="--",lw=1.25,color="#ba4a01")
    ax.plot(x,y,"o-",ms=4,color="#006282",lw=1.1)
    ax.text(.06,.93,site["name"].split()[1],transform=ax.transAxes,ha="left",va="top")
    ax.set_xlim(0,6)
    ax.set_ylim(.65,1.77)
    ax.set_yticks([.75,1.,1.25,1.5])
    ax.set_xticks([1,3,5])
    ax.tick_params(direction="in",top=True,right=True)
last = axes.flat[-1]
last.plot([],[],"o-",ms=4,color="#006282",lw=1.1,label="Map response")
last.plot([],[],"--",lw=1.25,color="#ba4a01",label="Linear fit")
last.plot([],[],":",color=".55",label="Axisymmetric")
last.tick_params(direction="in",top=True,right=True)
last.legend(frameon=False,loc="center")
fig.supxlabel("Radius / beam FWHM",fontsize=10,y=.032)
fig.supylabel("Relative dipole response",fontsize=10,x=.012)
for fmt in ("pdf","png"):
    fig.savefig("gain."+fmt,dpi=150)
print("GAIN_FIGURE_VERIFIED")
