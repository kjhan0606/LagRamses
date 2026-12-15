"""Directional exclusion envelope at fixed height, without a radial halo fit."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from rar_raydir import ratio_closed
from rar_direction import bounds


def main():
    d = np.genfromtxt("directions.csv", delimiter=",", names=True)
    old = np.genfromtxt("bounds.csv", delimiter=",", names=True)
    assert len(d)==2560 and len(old)==240
    keys=sorted(set(zip(d["box"], d["cell_pc"], d["q_ml"], d["bar_ml"])))
    assert len(keys)==20
    rows=[]
    mpl.rcParams.update({"font.family":"DejaVu Serif","mathtext.fontset":"stix","axes.linewidth":.65,
        "font.size":10,"xtick.labelsize":8.7,"ytick.labelsize":8.7,"axes.labelsize":11,
        "legend.fontsize":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
    fig,axes=plt.subplots(1,2,figsize=(6.98,2.54),sharex=True,sharey=True)
    fig.subplots_adjust(left=.109, right=.995, bottom=.195, top=.979, wspace=0)
    y_max=0.
    for ax,z in zip(axes,(.5,1.)):
        blocks = np.array([d[(d["box"]==l)&(d["cell_pc"]==c)&(d["q_ml"]==q)&
                             (d["bar_ml"]==b)&(d["z"]==z)] for l,c,q,b in keys])
        assert blocks.shape==(20,64)
        r=blocks["R"][0]
        assert np.all(blocks["R"]==r) and np.all(np.diff(r)>0)
        ax.set_xlim(0,21.8)
        ax.set_xticks([2,6,10,14,18])
        ax.set_ylim(-.06,2.32)
        ax.tick_params(which="both",top=True,right=True)
        ax.set_xlabel(r"$R\ \mathrm{(kpc)}$",labelpad=1.8)
        ax.text(.04,.95,rf"$z={z:.1f}\ \mathrm{{kpc}}$",va="top",transform=ax.transAxes)
        ax.axhline(0,color=".63",lw=.5)
        for q,col,ls in ((1.,"#125575","-"),(.6,"#ae4713","--"),(.4,"#126952","-."),(.2,"#5f536a",":")):
            L = ratio_closed(q)
            xx, yy = blocks["X"],blocks["Y"]
            assert np.all(xx>0.) and np.all(yy>0.) and np.min(r*yy-z*xx)>0.
            # Evaluate the analytic active facet independently for all 20 fields.
            delta = np.maximum(0.,(r*yy-L*z*xx)/(r+L*z))
            np.testing.assert_allclose(delta,bounds(r,z,xx,yy,L),rtol=1.e-12,atol=1.e-13)
            y=delta.min(axis=0)
            y_max=max(y_max,max(y))
            ax.plot(r,y,ls,color=col,lw=1.45,label=rf"$q_0={q:.1f}$")
            for j in range(len(r)):
                rows.append(dict(z=z,s=blocks["s"][0,j],R=r[j],min_q=q,floor=y[j]))
            j=y.argmax()
            print(z, q, "peak of common lower bound",y[j],"s and R",blocks["s"][0,j],r[j])
            if z==.5 and q==.6:
                assert blocks["s"][0,j]==3.49 and abs(y[j]-1.3896106571668825) < 1.e-10
                j8=np.flatnonzero(blocks["s"][0]>=8.)[0]
                assert abs(y[j8]-.8433648792914313)<1.e-10
                ax.plot(r[[j,j8]],y[[j,j8]],'o',ms=4.,color=col)
    assert y_max<1.9
    axes[0].set_ylabel(r"$E\ (10^{-11}\,\mathrm{m\,s^{-2}})$",labelpad=2.)
    axes[1].legend(loc="upper right",frameon=False,borderaxespad=.28,ncol=2,
                   handlelength=1.35,handletextpad=.3,columnspacing=.55,labelspacing=.12)
    fig.savefig("force_direction.pdf",metadata={"CreationDate":None})
    fig.savefig("force_direction.png",dpi=175)
    plt.close(fig)
    with Path("envelope.csv").open("x") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__=="__main__":
    main()
