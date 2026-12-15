"""Compare shifts from spacing, refinement and the alternative uniform scheme."""
import csv
from itertools import product
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

def index(path,cols):
    with open(path+".csv") as stream:
        rows=list(csv.DictReader(stream))
    out={tuple(r[k] for k in cols.split()):r for r in rows}
    if len(rows)!=len(out):
        raise ValueError("Duplicate "+path)
    return out

levels=("128","256","512")
maps=("natural","robust")
families=("nfw","dc14")
areas=list(product(("6","8"),("1","2")))
tags="map halo stellar_offset concentration_offset radius height"
a=index("native",tags)
b=index("gaps",tags)
u=index("resolution_gaps","weighting halo stellar_offset_dex concentration_offset_dex")
c=index("controls","n map R Z method")
ref=index("reference","n map")
if len(a)!=144 or a.keys()!=b.keys() or len(c)!=54 or len(u)!=36 or len(ref)!=6:
    raise ValueError("Unexpected sample")
points={}
for key,r in a.items():
    coarse=b[key]
    for n in levels[:2]:
        assert r["amr"+n]==coarse["amr"+n]
    data=[[(coarse if n!="512" else r)[method+n] for method in ("amr","matched","full")]
          +[u[key[:4]]["gap_"+n+"_dex"]] for n in levels]
    points[key]=np.array(data,float)
    np.testing.assert_allclose(np.diff(points[key][:,0]),[float(r[k]) for k in ("shift1","shift2")],atol=1e-14,rtol=0)
for k,(x,z) in product(maps,areas):
    points[k,"RAR","0.0","0.0",x,z]=np.array([[c[n,k,x,z,"amr"]["Q_E"],c[n,k,x,z,"matched"]["Q_E"],
                                               c[n,k,"0","0","full"]["Q_E"],ref[n,k]["Q_E"]] for n in levels],float)
plt.rcParams.update({"font.size":11,"font.family":"STIXGeneral","mathtext.fontset":"stix","pdf.fonttype":42,
                     "xtick.direction":"in","ytick.direction":"in"})
fig,axes=plt.subplots(2,3,figsize=(10.8,5.5),sharex=True,sharey="col",gridspec_kw={"wspace":.14,"hspace":0})
with open("spacing.csv","x") as stream:
    w=csv.writer(stream,lineterminator="\n")
    w.writerow("map control count min512 max512 max_mesh max_source max_scheme max_last_step shrinking sign_reversals nonnegative".split())
    for (i,k),(j,f) in product(enumerate(maps),enumerate(("RAR",*families))):
        group={tag:v for tag,v in points.items() if tag[:2]==(k,f)}
        vals=np.array(list(group.values()))
        if vals.shape!=((4 if f=="RAR" else 36),3,4) or not np.isfinite(vals).all():
            raise ValueError("Unmatched settings")
        x=vals[:,:,0]
        y=vals[:,-1,:]
        d1,d2=np.diff(x,axis=1).T
        row=[k,f,len(x),min(y[:,0]),max(y[:,0]),*np.max(abs(np.diff(y,axis=1)),axis=0),
             max(abs(d2)),sum(abs(d2)<abs(d1)),sum(d1*d2<0),sum(x.max(axis=1)>=0)]
        print(*row)
        w.writerow(row)
        v=np.array([a for tag,a in group.items() if float(tag[2])==float(tag[3])==0])*1000
        if v.shape!=(4,3,4):
            raise ValueError("Missing nominal halo")
        np.testing.assert_allclose(v[:,:,2:],np.repeat(v[:1,:,2:],4,axis=0),atol=1e-10,rtol=0)
        ax=axes[i,j]
        ax.grid(axis="y",lw=.45,color=".86")
        ax.tick_params(top=True,right=True)
        ax.set_xticks(range(3),["0.50","0.25","0.125"])
        ax.set_xlim(-.22,2.22)
        ax.fill_between(range(3),v[:,:,0].min(0),v[:,:,0].max(0),color="#9cc7db",alpha=.65)
        ax.plot(v[:,:,0].mean(0),"o-",ms=4,color="#07557d",label="AMR")
        ax.plot(v[0,:,2],"s--",ms=4,color="#ba4514",label="Uniform")
        ax.plot(v[0,:,3],"^:",ms=5,color="#634287",label="Alternate")
        ax.text(.05,.89,k.capitalize()+"     "+f.upper(),transform=ax.transAxes)
        if j==0:
            ax.set_ylabel("Bend difference (mdex)")
        if i==1:
            ax.set_xlabel("Cell width (kpc)")
for ax in axes[0]:
    lo,hi=ax.get_ylim()
    ax.set_ylim(lo-.15*(hi-lo),hi+.52*(hi-lo))
axes[0,0].legend(loc="upper left",bbox_to_anchor=(.01,.87),frameon=False,ncol=3,
                 borderaxespad=.15,handlelength=1.05,handletextpad=.2,columnspacing=.5)
fig.subplots_adjust(left=.078,right=.992,bottom=.10,top=.99)
for ext in ("pdf","png"):
    fig.savefig("spacing."+ext,dpi=145)
