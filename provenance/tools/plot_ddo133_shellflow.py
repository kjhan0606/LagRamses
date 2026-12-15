"""Age sensitivity of DDO 133 third harmonics after matching mean forces."""
import csv
from itertools import product
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"STIXGeneral","font.size":11,"pdf.fonttype":42,
                     "ytick.direction":"in","xtick.direction":"in"})
def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))
raw=read("coeff")
ref=read("distances")
t=np.arange(10,121,10)
r=np.arange(110,166,11)
x=np.log(r/132)
design=np.stack((np.ones(6),x),axis=1)
def array(view,edge,law):
    sel=[z for z in raw if z["view"]==view and z["exchange"]==edge and z["law"]==law]
    assert [(int(z["myr"]),float(z["arcsec"])) for z in sel]==list(product(t,r))
    return np.array([complex(float(z["c3r"]),float(z["c3i"])) for z in sel]).reshape(12,6)
def remove(z):
    return z-(design@np.linalg.lstsq(design,z.T,rcond=None)[0]).T
rows=[]
fig,axes=plt.subplots(1,2,figsize=(8.6,4.25),sharey=True,gridspec_kw={"wspace":0})
for ax,view,title in zip(axes,("0","9"),("P3 centre","Iorio centre")):
    ax.text(.04,.93,title,transform=ax.transAxes)
    for edge in ("False","True"):
        q=array(view,edge,"q")
        np.testing.assert_allclose(array(view,edge,"switch"),array(view,edge,"positive"),atol=1.e-10,rtol=0)
        for law in ("positive","decreasing","dc14"):
            h=array(view,edge,law)
            for metric,key,color in (("Full","third","#0068a6"),("Detrended","third_local","#bd4900")):
                a,b=(q,h) if metric=="Full" else (remove(q),remove(h))
                d=np.linalg.norm(a[:,None,:]-b[None,:,:],axis=2)
                old=[float(z[key]) for z in ref if z["view"]==view and z["exchange"]==edge and z["law"]==law]
                np.testing.assert_allclose(d.diagonal(),old,rtol=0,atol=1e-10)
                for side,mat in (("Q",d),("halo",d.T)):
                    for i,curve in enumerate(mat):
                        rows.append(dict(view=view,exchange=edge,law=law,metric=metric,source=side,
                            myr=t[i],matched=curve[i],nearest=curve.min(),nearest_myr=t[curve.argmin()]))
                        if t[i]==60 and law=="positive": print(view,edge,metric,side,curve[i],curve.min(),t[curve.argmin()])
                if law=="positive" and edge=="False":
                    ax.plot(t,d.diagonal(),color=color,lw=1.7,label=metric+"  ·  same age")
                    ax.plot(t,d.min(1),color=color,lw=1.4,ls="--",label=metric+"  ·  free halo age")
    ax.set_xlim(3,128)
    ax.set_xticks([20,40,60,80,100,120])
    ax.tick_params(right=True,top=True)
    ax.set_xlabel("QUMOND response age (Myr)")
    ax.legend(frameon=False,loc="upper right",fontsize=11,labelspacing=.15)
    ax.grid(axis="y",color=".88",lw=.5)
axes[0].set_ylim(0,4.25)
assert max(float(r["matched"]) for r in rows if r["law"]=="positive")<3.1
axes[0].set_ylabel(r"Third-harmonic distance (km s$^{-1}$)")
fig.subplots_adjust(left=.09,right=.985,top=.98,bottom=.14)
for ext in ("pdf","png"):
    fig.savefig("shell."+ext,dpi=150)
assert len(rows)==576
with open("ages.csv","x",newline="") as f:
    w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
