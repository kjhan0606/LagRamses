"""Display the conditional forecast, distinguishing single fields and joint bounds."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(name):
    with open(name+".csv") as f:
        return [r for r in csv.DictReader(f) if r["policy"]=="cover"]


fields = read("contributions")
joint = read("joint")
names = list(dict.fromkeys(r["name"] for r in fields))
assert len(names)==7
for r in joint:
    if r["sample"]=="all":
        group = [s for s in fields if r["noise"]==s["noise"] and r["prior"]==s["prior"]]
        assert len(group)==7 and sum(int(s["combinations"]) for s in group)==int(r["rank"])
        np.testing.assert_allclose(sum(float(s["mean_d2"]) for s in group),float(r["rms_d"])**2)
plt.rcParams.update({"font.size":10,"axes.labelsize":10,"axes.linewidth":.7,"pdf.fonttype":42})
fig,ax = plt.subplots(figsize=(6.2,4.0))
fig.subplots_adjust(left=.285,right=.98,top=.966,bottom=.15)
for i,table in enumerate([*[ [r for r in fields if r["name"]==name] for name in names],
                          [r for r in joint if r["sample"]=="all"]]):
    for k,prior in enumerate(("constant_sfr_broad","broad_formed_mass")):
        use = [r for r in table if r["prior"]==prior]
        vals = sorted([100*float(r["known_accuracy" if i<7 else "bound"]) for r in use])
        assert len(vals)==2 and vals[0]>=50
        y = 7-i+.11-.22*k
        ax.plot(vals,[y,y],color=("#146377","#bb4e1c")[k],marker=("o","s")[k],
                ms=4,lw=1.5,label=("Constant SFR","Formed mass")[k] if i==0 else None)
ax.axhline(.5,color="0.7",lw=.7)
ax.set(yticks=range(7,-1,-1),yticklabels=[n.split()[1].replace("-","−") for n in names]+["Joint upper bound"],
       xlabel="Correct choice (%)",ylim=(-.55,7.7))
ax.set_xlim(49.85,max(57.,ax.get_xlim()[1]+.2))
ax.tick_params(axis="y",length=0)
ax.tick_params(axis="x",direction="in",top=True)
ax.legend(frameon=False,loc="upper right",handlelength=1.)
for ext in ("png","pdf"):
    fig.savefig("seven."+ext,dpi=180)
print("SEVEN_FIGURE_VERIFIED")
