"""Summarize the split-companion response and the admissible radial fits."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

data=json.loads(Path("split.json").read_text())
fits=json.loads(Path("fits.json").read_text())["fits"]
r=np.array(data["radii_kpc"])
cases=data["cases"]
key="1792490" if "1792490" in cases else "1792331"
scale=cases[key]["dx_pc"]
colors=["#00608b","#ae4316","#59586d"]
plt.rcParams.update({"font.size":10,"font.family":"serif","mathtext.fontset":"stix",
                     "xtick.direction":"in","ytick.direction":"in","pdf.fonttype":42})
fig,axes=plt.subplots(3,1,figsize=(5.4,7.1),sharex=True,gridspec_kw={"hspace":0})
fig.subplots_adjust(left=.182,right=.975,bottom=.088,top=.985)
def series(ax,values,color,label,marker="o"):
    y=np.array([values(k) for k in cases])
    ax.fill_between(r,y.min(axis=0),y.max(axis=0),color=color,alpha=.19,lw=0)
    ax.plot(r,values(key),marker=marker,color=color,mfc="white",ms=3.8,lw=1.3,label=label)
def q(k,field):
    return np.array(cases[k]["qumond"][field])
for ax in axes:
    ax.tick_params(top=True,right=True)
    ax.set_xlim(.9,7.97)
    ax.axhline(0,color=".68",lw=.65)
    ax.set_xticks(np.arange(1,8))
series(axes[0],lambda k: q(k,"delta_kms"),colors[0],"QUMOND")
axes[0].text(.035,.89,"Pair minus single companion",transform=axes[0].transAxes)
axes[0].text(.035,.77,f"DDO 154 disc, {scale:g} pc grid",transform=axes[0].transAxes)
axes[0].set_ylabel(r"$\Delta V_{\rm eff}$ (km s$^{-1}$)")
axes[0].set_ylim(-.04,.414)
series(axes[1],lambda k:100*q(k,"cos2_radial"),colors[1],r"Radial, $\cos 2\phi$","s")
series(axes[1],lambda k:100*q(k,"sin2_azimuthal"),colors[0],r"Azimuthal, $\sin 2\phi$")
axes[1].set_ylabel(r"$\Delta g_2 / g_0$ (%)")
axes[1].set_ylim(-4.7,4.7)
axes[1].legend(loc="upper left",frameon=False,handlelength=1.6)
series(axes[2],lambda k:np.max(abs(np.array(fits[k]["shared"]["delta_kms"])),axis=0),
       colors[2],"Shared halo","s")
series(axes[2],lambda k:np.maximum(abs(np.array(fits[k]["one"]["delta_kms"][0])),
       abs(np.array(fits[k]["pair"]["delta_kms"][0]))),colors[1],"Separate haloes")
axes[2].set_ylabel(r"$\max|V_{\rm fit}-V_{\rm eff}|$ (km s$^{-1}$)")
axes[2].set_xlabel(r"$R$ (kpc)")
axes[2].margins(y=.23)
axes[2].legend(loc="lower left",frameon=False,ncol=2,handlelength=1.6,columnspacing=1)
fig.savefig("difference.pdf",metadata={"CreationDate":None})
fig.savefig("difference.png",dpi=165)
