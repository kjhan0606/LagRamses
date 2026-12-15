"""DDO 52 force curvatures and mesh response at fixed physical coverage."""
import json
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({"font.size":11,"font.family":"STIXGeneral","mathtext.fontset":"stix",
                     "xtick.direction":"in","ytick.direction":"in","pdf.fonttype":42})
rows=list(csv.DictReader(Path("gaps.csv").open()))
if len(rows)!=144:
    raise ValueError("Incomplete coverage grid")
fig,axes=plt.subplots(2,2,figsize=(8.1,5.8),sharex=True,sharey="row",
                      gridspec_kw={"hspace":0,"wspace":0})
blue,rust="#146286","#b54415"
meshes={n:json.loads(Path(f"extent{n}.json").read_text()) for n in (128,256)}
for col,key in enumerate(("natural","robust")):
    top,bot=axes[:,col]
    for ax in (top,bot):
        ax.set_xlim(-.55,3.55)
        ax.tick_params(right=True,top=True)
        ax.grid(axis="y",color="#d5dadd",lw=.55)
        ax.axhline(0,lw=.7,color=".25")
    top.text(.05,.89,"DDO 52     "+key.capitalize()+" weighting",transform=top.transAxes)
    for j,(r,h) in enumerate(((6,1),(8,1),(6,2),(8,2))):
        for family,dx,c,marker in (("nfw",-.12,blue,"o"),("dc14",.12,rust,"s")):
            sample=[s for s in rows if (s["map"],s["halo"],int(s["radius"]),int(s["height"]))==(key,family,r,h)]
            values=np.array([float(s["amr256"]) for s in sample])
            nominal,=[float(s["amr256"]) for s in sample if float(s["stellar_offset"])==float(s["concentration_offset"])==0]
            if len(values)!=9:
                raise ValueError("Missing halo")
            top.vlines(j+dx,min(values),max(values),colors=c,lw=1.7)
            top.plot(j+dx,nominal,marker,color=c,ms=5,label=family.upper() if not j else None)
        for n,dx,c,marker in ((128,-.10,blue,"o"),(256,.10,rust,"s")):
            case,=[s for s in meshes[n]["cases"] if (s["map"],s["radius"],s["height"])==(key,r,h)]
            delta=1000*(case["amr"][1]["bend"]-case["matched"][1]["bend"])
            bot.vlines(j+dx,0,delta,colors=c,lw=1.3)
            bot.plot(j+dx,delta,marker,color=c,ms=5,label=f"{64/n:.2f} kpc" if not j else None)
    top.set_ylim(-.102,.030)
    top.set_yticks([-.09,-.06,-.03,0])
    bot.set_ylim(-1.1,5.6)
    bot.set_yticks([-1,0,1,2,3,4,5])
    bot.set_xticks(range(4),["(6, 1)","(8, 1)","(6, 2)","(8, 2)"])
    bot.set_xlabel(r"AMR half-widths $(R,Z)$ (kpc)")
    top.legend(frameon=False,ncol=2,loc="upper left",bbox_to_anchor=(0,.77),handletextpad=.1)
    bot.legend(frameon=False,loc="upper right",handletextpad=.1)
axes[0,0].set_ylabel("QUMOND − halo bend (dex)")
axes[1,0].set_ylabel("QUMOND mesh shift (mdex)")
fig.subplots_adjust(left=.119,right=.988,bottom=.105,top=.982)
fig.savefig("ddo52.pdf")
fig.savefig("ddo52.png",dpi=145)
