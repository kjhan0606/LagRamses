"""Compare ring-mean force-equivalent speed shifts and two bend estimators."""
import csv
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

with open("summary.json") as f:
    scale=json.load(f)["kpc_per_arcsec"]*3.085677581491367e19
with open("mean.csv") as f:
    table=list(csv.DictReader(f))
with open("radial.csv") as f:
    rings=list(csv.DictReader(f))
if len(table)!=12 or len(rings)!=144:
    raise ValueError("Missing field samples")
plt.rcParams.update({"font.family":"STIXGeneral","font.size":11,"mathtext.fontset":"stix",
                     "pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes=plt.subplots(2,2,figsize=(8,5.8),sharey="row",gridspec_kw={"wspace":0,"hspace":.31})
t=np.log(2)/np.log(3)
def bend(x):
    return np.log10(x[[3,7,11]])@np.array([t-1,1,-t])
colors=["#095785","#bf501b"]
with open("speeds.csv","x") as f:
    writer=csv.writer(f,lineterminator="\n")
    writer.writerow("map n order arcsec original_kms filtered_kms shift_kms".split())
    for col,k in enumerate(("natural","robust")):
        top,bot=axes[:,col]
        for ax in (top,bot):
            ax.tick_params(top=True,right=True)
            ax.grid(axis="y",color=".87",lw=.5)
            ax.axhline(0,color=".25",lw=.65)
        top.text(.04,.91,"DDO 52    "+k.capitalize()+" weighting",transform=top.transAxes)
        for j,n in enumerate((256,512)):
            for order in (1,2,4):
                def match(r):
                    return (r["map"],int(r["n"]),int(r["order"]))==(k,n,order)
                row,=[r for r in table if match(r)]
                a,b,q=np.array([[float(r[x]) for x in ("arcsec","mean_B_si","mean_Q_si")]
                                for r in rings if match(r)]).T
                np.testing.assert_array_equal(a,np.arange(9,109,9))
                v=np.sqrt(a*scale*q)/1000
                if order==1:
                    b0,q0,v0=b,q,v
                    continue
                np.testing.assert_allclose(b,b0,rtol=1e-10,atol=0)
                change=bend(q/q0)
                np.testing.assert_allclose(change,float(row["delta_mean"]),rtol=0,atol=1e-12)
                dv=v-v0
                for values in zip(a,v0,v,dv,strict=True):
                    writer.writerow([k,n,order,*values])
                print(k,n,order,"peak km/s",max(abs(dv)),"triplet km/s",*dv[[3,7,11]],
                      "mean mdex",1000*change,"median mdex",1000*float(row["delta_median"]))
                if n==512:
                    top.plot(a,dv,"o-" if order==2 else "s--",ms=4,lw=1.2,
                             color=colors[order//2-1],label="Twofold" if order==2 else "Fourfold")
                x=2*j+order//2-1
                vals=1000*np.array([change,float(row["delta_median"])])
                bot.vlines(x,*vals,color=".6",lw=1)
                for i,label in enumerate(("Mean","Median")):
                    bot.plot(x,vals[i],"o" if i==0 else "s",ms=5,color=colors[i],label=label if x==0 else None)
        top.set_xticks([9,36,72,108])
        top.set_xlabel("Radius (arcsec)")
        bot.set_xticks(range(4),["Twofold","Fourfold"]*2)
        bot.set_xlim(-.45,3.45)
        bot.axvline(1.5,ls=":",lw=.8,color=".45")
        bot.set_xlabel("0.25 kpc                    0.125 kpc")
        top.legend(loc="upper left",bbox_to_anchor=(0,.89),ncol=2,frameon=False)
        bot.legend(loc="upper left",ncol=2,frameon=False)
for ax,head in zip(axes[:,0],(.54,.35)):
    lo,hi=ax.get_ylim()
    ax.set_ylim(lo-.04*(hi-lo),hi+head*(hi-lo))
axes[0,0].set_ylabel(r"$\Delta V_{\rm Q}$ (km s$^{-1}$)")
axes[1,0].set_ylabel("Bend residual shift (mdex)")
fig.subplots_adjust(left=.115,right=.99,bottom=.095,top=.99)
for ext in ("pdf","png"):
    fig.savefig("response."+ext,dpi=145)
