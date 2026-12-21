"""Two-site comparison of rms velocities with and without the matched force switch."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np

compact,wide = [json.loads(Path(k+".json").read_text()) for k in ("compact","wide")]
rows = [compact["l11"]]+[wide["apertures"][k] for k in ("2","4","12")]
assert wide["apertures"]["2"]["cells"]*512==compact["samples"]
np.testing.assert_allclose(wide["metadata"]["q"]["dx_kpc"],8*compact["dx_kpc"],rtol=1.e-7)
scale = wide["metadata"]["q"]["dx_kpc"]
plt.rcParams.update({"font.size":10,"axes.linewidth":.7,"xtick.direction":"in","ytick.direction":"in",
                     "xtick.top":True,"ytick.right":True,"font.family":"DejaVu Sans","mathtext.fontset":"dejavusans"})
fig,axes = plt.subplots(1,2,figsize=(7.25,4.2))
fig.subplots_adjust(left=.113,right=.981,top=.784,bottom=.155,wspace=0)
fig.text(.55,.94,"Early gas velocities at the same expansion factor",ha="center",fontsize=13)
fig.text(.55,.86,r"$a=0.010076$    $\cdot$    $0.729$ kpc cells    $\cdot$    volume-weighted rms",ha="center")
names = ["Pilot, 2","Wide, 2","Wide, 4","Wide, 12"]
categories = [("q_minus_l",r"QUMOND $-$ $\Lambda$CDM","#30363e","o"),
              ("q_minus_l_after_reference","Initial motion removed","#007e83","s"),
              ("q_minus_n","Gravity response","#c35519","D")]
output = {}
for ax,group,title in zip(axes,("full","within"),("Aperture mean removed","Parent means removed")):
    ax.set_xscale("log")
    ax.set_xlim(8.e-5,80)
    ax.set_ylim(-2.65,4.15)
    ax.set_yticks([3,2,1,0])
    ax.set_yticklabels(names if group=="full" else [])
    ax.xaxis.set_major_locator(FixedLocator([.001,.01,.1,1.,10.]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:f"{v:g}"))
    ax.grid(axis="x",which="major",color=".9",lw=.65)
    ax.set_axisbelow(True)
    ax.text(.04,.955,title,va="top",transform=ax.transAxes)
    ax.axhline(2.5,ls=":",color=".7",lw=.8)
    output[group] = {}
    for f,label,c,m in categories:
        values = np.array([row[group]["velocity_kms"][f] for row in rows])
        assert np.all((values>ax.get_xlim()[0]) & (values<ax.get_xlim()[1]))
        output[group][f] = values.tolist()
        ax.scatter(values,[3,2,1,0],marker=m,s=35,c=c,label=label,zorder=4)
    if group=="full":
        ax.legend(loc="lower left",frameon=False,handletextpad=.4,borderaxespad=.36)
    else:
        ax.text(.04,.055,"Radii in parent cells\nPilot at L11 after averaging\nWide at native L11",transform=ax.transAxes,
                va="bottom",linespacing=1.42)
    ax.set_xlabel(r"Velocity difference (km s$^{-1}$)")
fig.savefig("velocities.pdf",bbox_inches="tight",pad_inches=.06)
fig.savefig("velocities.png",dpi=165,bbox_inches="tight",pad_inches=.06)
print(json.dumps(output,indent=2,allow_nan=False))
