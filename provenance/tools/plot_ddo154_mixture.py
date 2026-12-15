"""Render the saved common pressure intervals from Grammar 1751158."""
from pathlib import Path
import hashlib
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


def intervals(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != "ddafaa17f8621285ddebd70d92b53a731822c21f447ca518a2259f3e5394f192":
        raise ValueError("Expected the original 1751158 pressure output")
    data = json.loads(raw)
    rows = {}
    for record in data["joint_pressure"]:
        key = (record["height_kpc"],record["anchor"])
        mixture = record["covariance_mixture"]
        def bounds(metric,model):
            result = mixture[metric][model]["sufficient"]
            return result["bounds"] if result else None
        rows[key] = [[bounds(metric,model) for model in ("nfw","qumond")]
                     for metric in ("shape","bends")]
    if rows[.2,"sparc_m_l_0p5"] != rows[.2,"zhang_photometry"]:
        raise ValueError("Distinct thin-disc intervals cannot share a row")
    return [rows[.2,"sparc_m_l_0p5"],rows[.65,"sparc_m_l_0p5"],rows[.65,"zhang_photometry"]]


def render(output):
    source = Path(__file__).resolve().parents[1]/"results/ddo154_pressure_1751158/vertical.json"
    blue,orange,grey,ink = "#176393","#b44b15","#dde2e7","#222a34"
    plt.rcParams.update({"font.size":11,"font.family":"STIXGeneral","mathtext.fontset":"stix",
                         "text.color":ink,"axes.labelcolor":ink,"axes.linewidth":.7,"pdf.fonttype":42})
    fig = plt.figure(figsize=(160/25.4,3.10))
    ax = fig.add_axes([.326,.185,.646,.79])
    ax.set(xlim=(0,1),ylim=(-.65,7.25),xlabel=r"Fraction $x$ of the correction in log speed")
    ax.set_xticks([0,.2,.4,.6,.8,1],["0","0.2","0.4","0.6","0.8","1"])
    ax.set_yticks([])
    ax.tick_params(direction="in",length=2.5)
    ax.legend(handles=[Patch(facecolor=c,label=s) for c,s in
                       ((blue,"NFW"),(orange,"QUMOND"),(grey,"No uniform ranking"))],
              loc="upper center",frameon=False,handlelength=1.,handletextpad=.4,
              columnspacing=1.25,ncol=3,borderaxespad=.35)
    for j,(label,pair) in enumerate(zip(("Both haloes","SPARC","Zhang"),intervals(source),strict=True)):
        top = 5.32-2.24*j
        ax.text(-.465,top-.42,label+"\n"+("0.20" if not j else "0.65")+" kpc",va="center")
        for i,(name,bounds) in enumerate(zip(("Shape","Bends"),pair,strict=True)):
            y = top-.84*i
            ax.text(-.035,y,name,ha="right",va="center")
            ax.barh(y,1.,height=.64,color=grey)
            for color,span in zip((blue,orange),bounds,strict=True):
                if span is None:
                    continue
                low,high = span
                ax.barh(y,high-low,left=low,height=.64,color=color)
                for value in span:
                    if 0<value<1:
                        right = value==high
                        ax.text(value+(.016 if right else -.016),y,f"{value:.3f}",
                                color=ink,ha="left" if right else "right",va="center",fontsize=10)
    fig.savefig(output,metadata={"CreationDate":None})
    plt.close(fig)


if __name__ == "__main__":
    render(sys.argv[1])
