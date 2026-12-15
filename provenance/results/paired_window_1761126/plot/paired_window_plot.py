"""Render measured and initial-force contrasts on the common 64^3 window."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(path):
    return np.genfromtxt(path,delimiter=",",names=True)


def main():
    if not __debug__:
        raise ValueError("Checks required")
    rows=read("shells.csv")
    bands=read("response.csv")
    a=rows[rows["window"]==64]
    assert len(rows)==46 and len(bands)==11
    np.testing.assert_equal(a["hi"],np.arange(1,32))
    assert sum(a["count"][:15])==14146 and sum(a["count"][15:])==110340
    # Projection and angular terms give an independent check on vector
    # distances and normalization, including all small shells.
    for recorded in [rows,bands]:
        for pred,ref,cos,dist in [
            ("prediction","D128","cosine_D","prediction_D"),
            ("prediction","U128","cosine_filtered","prediction_filtered"),
            ("folded","D128","cosine_folded","prediction_folded")]:
            r=recorded[pred]/recorded[ref]
            np.testing.assert_allclose(recorded[dist]**2,(1-r)**2+2*r*(1-recorded[cos]),
                                       atol=2.e-14,rtol=2e-13)
    for band in bands:
        group=rows[(rows["window"]==band["window"])&(rows["lo"]>=band["lo"])&(rows["hi"]<=band["hi"])]
        for err,n in [("mesh","D128"),("mesh_filtered","U128"),
                      ("prediction_filtered","U128"),("prediction_folded","D128"),
                      ("alias128","U128"),("alias_forecast","prediction")]:
            rebuilt=np.linalg.norm(group[err]*group[n])/np.linalg.norm(group[n])
            np.testing.assert_allclose(rebuilt,band[err],atol=1e-14,rtol=1e-13)
    print("Rechecked angular identities and pooled shell distances.")
    mpl.rcParams.update({"font.family":"DejaVu Serif","mathtext.fontset":"stix",
        "axes.linewidth":.65,"font.size":10,"xtick.labelsize":8.7,"ytick.labelsize":8.7,
        "axes.labelsize":11,"legend.fontsize":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
    fig,(top,bot)=plt.subplots(2,1,figsize=(3.43,4.16),sharex=True)
    fig.subplots_adjust(left=.197,right=.979,top=.981,bottom=.117,hspace=0.)
    blue,red,grey="#006886","#b25018","#57545c"
    j=a["hi"]
    for ax in (top,bot):
        ax.set_yscale("log")
        ax.set_xlim(.15,31.9)
        ax.set_xticks([1,5,10,15,20,25,31])
        ax.tick_params(which="both",top=True,right=True)
        ax.axvspan(15.5,31.9,color="#edf1f3",lw=0,zorder=0)
    top.set_ylabel("Contrast norm")
    top.plot(j,a["U128"],"o-",color=blue,lw=1.,ms=3.1,label=r"$128^3$ gas pair")
    top.plot(j,a["prediction"],"s",color=red,lw=.85,ms=4.6,mfc="none",mew=.8,label="Prediction")
    top.set_ylim(min(1.e-8,min(a["U128"])*.56),1.5e-4)
    top.set_yticks([1.e-8,1.e-7,1.e-6,1.e-5])
    bot.set_xlabel(r"Shell upper limit $j$",labelpad=2)
    bot.set_ylabel("Distance (%)")
    bot.plot(j,100*a["mesh_filtered"],"o-",color=blue,lw=1.,ms=3.15,label="Mesh change")
    bot.plot(j,100*a["prediction_filtered"],"s--",color=red,lw=.9,ms=3.5,mfc="white",label="Prediction")
    bot.plot(j,100*a["alias128"],"^:",color=grey,lw=.85,ms=3.6,mfc="white",label="Folding")
    for line in bot.lines:
        print(line.get_label(),min(line.get_ydata()),max(line.get_ydata()))
    ymin=min(np.min(line.get_ydata()) for line in bot.lines)
    ymax=max(np.max(line.get_ydata()) for line in bot.lines)
    assert ymin>0.
    bot.set_ylim(min(.001,ymin*.6),max(250.,ymax*1.7))
    bot.set_yticks([.01,.1,1.,10.,100.],labels=["0.01","0.1","1","10","100"])
    for ax,loc in [(top,"upper right"),(bot,"lower right")]:
        ax.legend(loc=loc,frameon=False,borderaxespad=.12,handlelength=1.45,handletextpad=.32,labelspacing=.16)
        for line in ax.lines:
            assert (line.get_ydata()>ax.get_ylim()[0]).all() and (line.get_ydata()<ax.get_ylim()[1]).all()
    fig.savefig("gas_window.pdf",metadata={"CreationDate":None})
    fig.savefig("gas_window.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
