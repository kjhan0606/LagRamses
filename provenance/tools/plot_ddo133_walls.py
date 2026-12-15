"""Single-boundary effects on six complex third-harmonic differences."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({"font.family":"STIXGeneral","font.size":11,"mathtext.fontset":"stix",
                     "pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes=plt.subplots(1,3,figsize=(9,3.8),sharex=True,sharey=True,gridspec_kw={"wspace":0})
largest=0
for ax,name,title in zip(axes,("fit","11","16.5"),("Fitted profile","H I smoothing 11″","H I smoothing 16.5″")):
    with open(name+".csv") as f:
        rows=[r for r in csv.DictReader(f) if r["law"]=="gap" and r["rings"]=="6" and r["lo"]=="0" and r["hi"]=="24"]
    t=np.array([int(r["myr"]) for r in rows])
    np.testing.assert_array_equal(t,np.arange(10,121,10))
    ax.tick_params(top=True,right=True)
    ax.text(.06,.92,title,transform=ax.transAxes)
    for k,label,c,style in (("inner","Inner boundary","#0072ae","-o"),("outer","Outer boundary","#c64b1a","--s")):
        y=np.array([float(r[k]) for r in rows])
        if not np.isfinite(y).all() or min(y)<0:
            raise ValueError("Invalid norm")
        largest=max(largest,max(y))
        ax.plot(t,y,style,color=c,lw=1.6,label=label,ms=3)
    ax.legend(loc="upper left",bbox_to_anchor=(.01,.90),frameon=False,handlelength=1.9)
    ax.set_xlabel("Time (Myr)")
    ax.grid(axis="y",lw=.5,color=".87")
    ax.set_xlim(3,129)
    ax.set_xticks([30,60,90,120])
    print(name,"max interaction",max(float(r["interaction"]) for r in rows))
    for r in rows[2::3]:
        print(name,*[r[k] for k in ("myr","inner","outer","both","interaction")])
axes[0].set_ylim(-.02,largest*1.5)
axes[0].set_ylabel(r"Change in contrast (km s$^{-1}$)")
fig.subplots_adjust(left=.083,right=.989,top=.97,bottom=.155)
for ext in ("pdf","png"):
    fig.savefig("walls."+ext,dpi=160)
