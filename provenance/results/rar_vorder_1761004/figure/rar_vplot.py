"""Recompute the two-height test from the force pairs and draw the PRL figure."""
import csv
from itertools import product
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
import numpy as np


def save(name,records):
    with Path(name).open("x") as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def read():
    fields=json.loads(Path("profiles.json").read_text())
    with Path("bounds.csv").open() as f:
        bounds=list(csv.DictReader(f))
    domain=("box","cell_kpc","h","ml")
    table={tuple(r[k] for k in domain):r for r in fields}
    assert len(table)==24 and len(bounds)==192
    records=[]
    for d in bounds:
        L,dx,hq,hb,mq,mb=(float(d[k]) for k in ("box","cell_kpc","hq","hb","mq","mb"))
        q=table[L,dx,hq,mq]["qumond"]
        b=table[L,dx,hb,mb]["newtonian"]
        yp=np.subtract(q[0],b[0])
        yq=np.subtract(q[1],b[1])
        assert min(yp)>0. and min(yq)>0.
        w=2*yp-yq
        fraction=1.-yq/(2.*yp)
        e=max(0.,min(w)/3.)
        lower=max(0.,min(fraction))
        expected=[float(d[k]) for k in ("min_margin","min_error","min_fraction")]
        np.testing.assert_allclose([min(w)/2.,e,lower],expected,rtol=0.,atol=2e-14)
        # With a shared gas height a Newtonian mass between endpoints
        # produces an affine force at each ray. Combined error budgets
        # reduce the numerator by 3 epsilon.
        k=int(np.argmin(fraction))
        p=int(np.argmin(w))
        records.append(dict(hq=hq,hb=hb,L=L,dx=dx,mq=mq,mb=mb,
                            min_sign=min(w)/2.,error=e,lower=lower,
                            fraction_az=k,YP=yp[k],YQ=yq[k],
                            error_az=p,EP=yp[p],EQ=yq[p]))
    assert len({tuple(d[k] for k in ("L","dx","mq","mb","hq","hb")) for d in records})==192
    return records


def main():
    if not __debug__:
        raise ValueError("Checks required")
    records=read()
    save("recheck.csv",records)
    hs=[.1,.2,.4,.8]
    mat=np.zeros((4,4))
    stats=[]
    for i,j in product(range(4),repeat=2):
        group=[d for d in records if d["hq"]==hs[i] and d["hb"]==hs[j]]
        assert len(group)==12
        best=min(group,key=lambda d:d["lower"])
        m=min(group,key=lambda d:d["min_sign"])
        mat[i,j]=best["lower"]*100.
        stats.append(dict(hq=hs[i],hb=hs[j],percentage=mat[i,j],gap=m["min_sign"],
                          error=m["error"],min_YP=best["YP"],min_YQ=best["YQ"],
                          min_error_YP=m["EP"],min_error_YQ=m["EQ"]))
        print("hq,hb,percent,error",hs[i],hs[j],mat[i,j],m["error"])
    save("heights.csv",stats)
    print("Lowest matched fraction",min(np.diag(mat)),"lowest free",np.min(mat))
    print("Free worst signed difference",min(records,key=lambda d:d["min_sign"]))
    mpl.rcParams.update({"font.family":"DejaVu Serif","mathtext.fontset":"stix","axes.linewidth":.65,
        "font.size":10,"xtick.labelsize":8.7,"ytick.labelsize":8.7,"axes.labelsize":11,
        "legend.fontsize":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
    fig,(ax,hm)=plt.subplots(1,2,figsize=(6.98,2.44),gridspec_kw={"width_ratios":[1.14,1.]})
    fig.subplots_adjust(left=.084,right=.99,bottom=.193,top=.972,wspace=.325)
    # Kuzmin b=1, z_P=1/2, z_Q=1, R_P^2=R_Q^2+(3/4)/q0^2.
    # The lower bound uses monotonic t F(t). All plotted D=t_P-t_Q are positive.
    x=np.linspace(0.,30.,601)
    curves=[]
    for q,ls,color in [(.40,"-","#195581"),(.20,"--","#bc5516"),(.10,"-.","#28735a")]:
        tp=x*x+.75/q**2+2.25
        tq=x*x+4.
        assert min(tp-tq)>0
        low=np.maximum(0.,1.-2*tp/(3*tq))
        direct=1.-(2./3.)*(np.sqrt(tp)*(.5+np.sqrt(.25+tp)))/(np.sqrt(tq)*(.5+np.sqrt(.25+tq)))
        assert (np.maximum(0.,direct)>=low-1.e-14).all()
        if q==.10:
            np.testing.assert_allclose(low[x==20.],1.-477.25/606.,rtol=1e-14)
        ax.plot(x,100*low,ls,color=color,lw=1.6,label=rf"$q_0={q:.2f}$")
        curves.extend(dict(RQ_over_b=r,q0=q,percentage=100.*f) for r,f in zip(x,low))
    save("kuzmin.csv",curves)
    ax.set_xlim(0,30)
    ax.set_ylim(-1.1,41.5)
    ax.set_xticks([0,5,10,15,20,25,30])
    ax.set_yticks([0,10,20,30])
    ax.tick_params(top=True,right=True)
    ax.set_xlabel(r"$R_Q/b$",labelpad=2)
    ax.set_ylabel(r"Lower bound on $f_{<}$ (%)",labelpad=1.8)
    ax.text(.035,.955,"Kuzmin disc",transform=ax.transAxes,va="top")
    ax.legend(loc="lower right",frameon=False,handlelength=1.9,handletextpad=.35,
              labelspacing=.16,borderaxespad=.22)
    cmap=LinearSegmentedColormap.from_list("ink",["#f3f5f5","#94c9c5","#327b8a","#113b5e"])
    for i,j in product(range(4),repeat=2):
        val=mat[i,j]
        rgba=cmap(val/max(40.,np.max(mat)))
        rect=Rectangle((j,i),1,1,facecolor=rgba,edgecolor="w",lw=.7)
        hm.add_patch(rect)
        label=f"{np.floor(val*10)/10:.1f}" if val>=.1 else ("0" if val==0 else "<0.1")
        hm.text(j+.5,i+.50,label,va="center",ha="center",fontsize=10.,
                color="white" if np.dot([.213,.715,.072],rgba[:3])<.55 else "#0e2335")
    hm.set_xlim(0,4)
    hm.set_ylim(4,-.69)
    hm.set_xticks(np.arange(4)+.5,[str(x) for x in hs])
    hm.set_yticks(np.arange(4)+.5,[str(x) for x in hs])
    hm.set_xlabel(r"$h_{\rm N}$ (kpc)",labelpad=2)
    hm.set_ylabel(r"$h_{\rm Q}$ (kpc)",labelpad=1.8)
    hm.text(.5,.935,r"NGC 2403,  $f_{<}$ bound (%)",ha="center",va="center",transform=hm.transAxes)
    fig.savefig("vertical_order.pdf",metadata={"CreationDate":None})
    fig.savefig("vertical_order.png",dpi=185)
    plt.close(fig)


if __name__=="__main__":
    main()
