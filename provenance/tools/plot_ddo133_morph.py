import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"STIXGeneral","font.size":11,"pdf.fonttype":42,
                     "ytick.direction":"in","xtick.direction":"in"})
with open("scores.csv") as f:
    rows=[r for r in csv.DictReader(f) if r["subset"]=="all"]
assert len(rows)==400
fig,axes=plt.subplots(1,2,figsize=(8,4.3),sharey=True,gridspec_kw={"wspace":0})
for ax,gas in zip(axes,("natural","robust")):
    ax.text(.04,.93,gas.capitalize()+" weighting",transform=ax.transAxes)
    for law,name,c in (("q","QUMOND","#0069a5"),("d","DC14","#bb4900")):
        for kind,label,style in (("full","closed","-"),("reservoir","exchange","--")):
            t=np.arange(0,241,10)
            yy=[]
            for w in (11.,16.5):
                vals=[r for r in rows if r["gas"]==gas and r["law"]==law and r["kind"]==kind and float(r["width"])==w]
                np.testing.assert_array_equal(t,[int(r["myr"]) for r in vals])
                yy.append([float(r["ratio"]) for r in vals])
            y=np.mean(yy,axis=0)
            ax.fill_between(t,*yy,color=c,alpha=.22)
            ax.plot(t,y,style,color=c,lw=1.6,label=name+", "+label)
            i=y.argmin()
            ax.plot(t[i],y[i],"o",ms=4,color=c)
            print(gas,law,kind,t[i],y[i],max(y))
    ax.set_xlim(-4,244)
    ax.set_xticks([0,40,80,120,160,200,240])
    ax.set_xlabel("Time (Myr)")
    ax.tick_params(top=True,right=True)
    ax.grid(axis="y",color=".87",lw=.5)
    ax.legend(loc="upper right",frameon=False,fontsize=11,handlelength=1.6,labelspacing=.15)
axes[0].set_ylabel("Density residual / initial residual")
axes[0].set_ylim(.45,.45+1.53*(axes[0].dataLim.ymax-.45 if axes[0].dataLim.ymax>axes[1].dataLim.ymax else axes[1].dataLim.ymax-.45))
fig.subplots_adjust(left=.1,right=.98,top=.97,bottom=.14)
for ext in ("png","pdf"):
    fig.savefig("morph."+ext,dpi=145)
