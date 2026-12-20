"""Show the orientation of the images and the common-sky velocity sensitivity."""
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

shape = json.loads(Path("shape.json").read_text())
data = json.loads(Path("sky.json").read_text())["rows"]
plt.rcParams.update({"font.size":10, "font.family":"serif", "mathtext.fontset":"stix",
                     "xtick.direction":"in", "ytick.direction":"in", "pdf.fonttype":42})
fig, (ax,bx) = plt.subplots(1, 2, figsize=(7.25,3.5))
fig.subplots_adjust(left=.085,right=.985,bottom=.205,top=.97,wspace=.36)
blue, red, green = "#0b5d85", "#a54018", "#247352"
for panel in (ax,bx):
    panel.tick_params(top=True,right=True)
    panel.grid(axis="y",color=".9",lw=.4)
    panel.set_axisbelow(True)
for name, title, marker, col in (("stars","3.6 μm","o",red),("r05","H I  r05","^",blue),("r00","H I  r00","s",green)):
    rows = [row for row in shape["sectors"] if row["origin"]=="survey"]
    x = np.array([z["radius"] for z in rows])
    angle = np.array([z[name]["pa"] for z in rows])
    ax.plot(x,angle,marker=marker,ms=4,mfc="white",color=col,label=title, lw=1.15)
ax.set(xlabel=r"Sky radius (arcsec)", ylabel=r"Brightness PA (deg)", xlim=(34,142),
       xticks=[40,56,72,88,104,120,136],ylim=(25,71))
ax.legend(frameon=False,loc="lower left",handlelength=1.35)
bx.set_yscale("log")
bx.set(ylabel=r"Residual rms (km s$^{-1}$)",ylim=(.008,22),xlim=(-.48,2.48))
bx.set_yticks([.01,.03,.1,.3,1,3,10],labels=["0.01","0.03","0.1","0.3","1","3","10"])
groups=(("hi_geometry","hi_ir"),("inner_hi","inner_ir"),("ir_hi","infrared_geometry"))
for footprint, col, label, shift in (
        ("hi_geometry",blue,"H I sky positions",-.11),("infrared_geometry",red,"IR sky positions",.11)):
    for i, group in enumerate(groups):
        v = [z["cap"]["1.0"] for z in data if z["geometry"] in group and
             z["window"]==footprint and z["grid"]==512]
        assert len(v)==8
        print(footprint,group,min(v),max(v))
        bx.plot([i+shift]*2, [min(v),max(v)], color=col,lw=2.2,marker="_",ms=9,
                label=label if i==0 else None)
        bx.scatter([i+shift]*8,v,color=col,marker="o",s=8,zorder=3)
bx.set_xticks([0,1,2], labels=["Global H I\n42.17°","Inner H I\n58.70°","Infrared\n60.70°"])
bx.legend(frameon=False,loc="upper right",handlelength=1.4)
fig.savefig("orientation.pdf",metadata={"CreationDate":None})
fig.savefig("orientation.png",dpi=150)
