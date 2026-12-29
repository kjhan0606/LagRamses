"""Check exterior relative accelerations before and after a tidal correction."""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator


def main():
    names = ("434","451","470","487","503","1059","q_parent")
    panels = [("l","gas","ΛCDM gas","#205e9a","o"),
              ("l","total","ΛCDM gas + CDM","#218069","^"),
              ("q","gas","QUMOND gas","#bb481b","s")]
    data = {}
    with open("tides.csv") as f:
        for r in csv.DictReader(f):
            stage,model,source,site=(r.pop(k) for k in ("stage","model","source","site"))
            key=(stage,model,source,site,int(r.pop("cut_cells")))
            assert key not in data
            a = {k:float(v) for k,v in r.items()}
            assert np.isfinite(list(a.values())).all()
            # Error of a uniform field, and of adding its constant tidal tensor.
            a["uniform"] = a["rms_ext"]/a["rms_int"]
            a["with_shear"] = a["after_shear_over_internal_rms"]
            np.testing.assert_allclose(a["with_shear"]**2+a["shear_over_internal_rms"]**2,
                                       a["uniform"]**2,atol=1.e-17,rtol=1.e-10)
            T=np.array([[a["T"+"xyz"[min(i,j)]+"xyz"[max(i,j)]+"_Myr2"] for j in range(3)] for i in range(3)])
            np.testing.assert_allclose(np.linalg.norm(T),a["tidal_norm_Myr2"],rtol=1.e-10)
            assert abs(np.trace(T))<1.e-10*np.linalg.norm(T)
            data[key]=a
    assert len(data)==210
    rows=[]
    for stage in ("epoch","resume","extend","step621"):
        for m,src,*_ in panels:
            if m=="l" and stage=="step621":
                continue
            for cut in (4,8,16):
                sites=[data[stage,m,src,s,cut] for s in names]
                a=sites[1]
                for k in ("rms_ext_over_mean","uniform","with_shear","shear_variance_fraction",
                          "centre_vs_fit","tidal_norm_Myr2"):
                    vals=[d[k] for d in sites[:-1]]
                    rows.append(dict(stage=stage,z=a["z"],model=m,source=src,cut_cells=cut,metric=k,
                                     G451=a[k],Q_peak=sites[-1][k],median_six=np.median(vals),
                                     minimum_six=min(vals),maximum_six=max(vals)))
    with open("sensitivity.csv","x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    plt.rcParams.update({"font.size":10,"xtick.direction":"in","ytick.direction":"in"})
    fig,ax=plt.subplots(2,1,figsize=(7.1,4.9),sharex=True,sharey=True,gridspec_kw=dict(hspace=0))
    extremes=[]
    report={}
    for j,(m,src,label,color,marker) in enumerate(panels):
        a=[data["extend",m,src,s,8] for s in names]
        x=np.arange(len(names))+(j-1)*.18
        for axis,k in zip(ax,("uniform","with_shear")):
            v=np.array([d[k] for d in a])
            assert min(v)>0
            extremes.extend(v.tolist())
            axis.plot(x,v,marker=marker,ls="none",ms=5.6,color=color,label=label)
        report[label]={s:a[n] for n,s in enumerate(names) if s in ("451","q_parent")}
    Path("focus.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n")
    lo,hi=np.log10([min(extremes),max(extremes)])
    hi=max(0.,hi)
    for axis,title in zip(ax,("a   Uniform field","b   Uniform field and tidal shear")):
        axis.set_yscale("log")
        axis.set_ylim(10**(lo-.22),10**(hi+max(.8,.52*(hi-lo))))
        axis.yaxis.set_major_locator(LogLocator(numticks=5))
        axis.axhline(1.,color=".45",lw=.85,ls="--",zorder=-1)
        axis.axvspan(.55,1.45,color="#ebf2f6",zorder=-2)
        axis.tick_params(top=True,right=True)
        axis.set_ylabel(r"$\sigma_{\rm res}/\sigma_{\rm int}$")
        axis.text(.025,.925,title,weight="bold",transform=axis.transAxes,va="top")
    ax[0].legend(loc="upper right",frameon=False,handlelength=1,handletextpad=.3,columnspacing=1,
                 bbox_to_anchor=(1.,.99),ncol=3)
    ax[1].set_xticks(np.arange(len(names)),list(names[:-1])+["Q peak"])
    ax[1].set_xlabel("Comoving site")
    for ext in ("pdf","png"):
        fig.savefig("tides."+ext,dpi=180,bbox_inches="tight")


if __name__=="__main__":
    main()
