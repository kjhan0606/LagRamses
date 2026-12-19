"""Growth of the relative gas contrast and the absolute model difference."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import numpy as np


def plot():
    data=json.loads(Path("summary.json").read_text())
    plt.rcParams.update({"font.size":10,"axes.labelsize":10,"legend.fontsize":10,
                         "axes.linewidth":.8,"pdf.fonttype":42,"mathtext.fontset":"dejavusans"})
    fig,axes=plt.subplots(1,2,figsize=(7.4,3.5),sharey=True)
    fig.subplots_adjust(left=.102,right=.99,bottom=.205,top=.985,wspace=0.)
    x=np.array([24.4140625,48.828125,97.65625])
    for ax,key,title in zip(axes,("q_over_l_growth","gap_growth"),
                            (r"Amplitude ratio  $\sigma_Q/\sigma_\Lambda$",
                             r"Field difference  $\mathrm{rms}(\delta_Q-\delta_\Lambda)$")):
        ax.set_xscale("log",base=2)
        ax.set_xlim(18,133)
        ax.set_ylim(-2,30)
        ax.axhline(0,color="#6b7581",lw=.7,ls=":")
        ax.set_xticks(x,[f"{v:.1f}" for v in x])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_yticks([0,5,10,15,20,25])
        ax.tick_params(which="both",direction="in",top=True,right=True,pad=5)
        ax.text(.5,.95,title,va="top",ha="center",transform=ax.transAxes)
        for level,color,marker in (("13","#bf5416","s"),("14","#125783","o")):
            for mode,style,label in (("centered","-","mean"),("detrended","--","plane")):
                rows=[r for r in data[level]["rows"] if r["mode"]==mode]
                np.testing.assert_allclose(x,[r["block_kpc_h"] for r in rows],rtol=0,atol=0)
                y=[]
                for row in rows:
                    def value(t):
                        v=row[t]
                        return v["q_rms"]/v["l_rms"] if key=="q_over_l_growth" else v["field"]["q_to_l_rms"]
                    ratio=value("late")/value("early")
                    np.testing.assert_allclose(ratio,row["interval"][key],rtol=1.e-12)
                    y.append(100*(ratio-1))
                ax.plot(x,y,ls=style,color=color,marker=marker,lw=1.3,ms=5.2,mew=1.1,
                        mfc=color if style=="-" else "white",label=f"L{level}, {label} removed")
    axes[0].legend(loc="upper left",bbox_to_anchor=(.04,.84),frameon=False,
                   handlelength=2.2,labelspacing=.4,borderaxespad=0.)
    axes[0].set_ylabel("Change over the interval (%)")
    axes[1].text(.5,.24,"Pilot zoom at "+r"$l_{\rm PP}$"+"\n"+r"$z=98.25$ to $84.47$",
                 ha="center",va="center",transform=axes[1].transAxes)
    fig.text(.54,.043,r"Comoving block width ($h^{-1}$ kpc)",ha="center")
    fig.savefig("growth.pdf",metadata={"CreationDate":None,"ModDate":None})
    fig.savefig("growth.png",dpi=160)


if __name__=="__main__":
    plot()
