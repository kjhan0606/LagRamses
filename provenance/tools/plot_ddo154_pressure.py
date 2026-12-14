"""Render Grammar 1749741 tabulated speeds and fixed-halo distances."""
from pathlib import Path
import hashlib
import json
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

path = Path(__file__).resolve().parents[1]/"results/ddo154_force_grid_1749741/profile.json"
if hashlib.sha256(path.read_bytes()).hexdigest() != "827c7c8264243893dd3c53dff34f2de9acf4291d8bd1e80cf2bb1aab13608885":
    raise ValueError("Expected the original DDO 154 profile archive")
data = json.loads(path.read_text())
obs = data["observations"]
assert obs["circular"]["cov_dex2"] == obs["rotation_fixed_cov"]["cov_dex2"]
r = [data["field_radii_kpc"][i] for i in data["scored_indices"]]
v,u = (obs[k]["speed_kms"] for k in ("circular","rotation_fixed_cov"))
blue,red,ink = "#176393","#b44b15","#222a34"
plt.rcParams.update({"font.size":11,"font.family":"STIXGeneral","mathtext.fontset":"stix",
                     "axes.labelcolor":ink,"text.color":ink,"xtick.direction":"in","ytick.direction":"in",
                     "axes.linewidth":.7,"pdf.fonttype":42})
fig = plt.figure(figsize=(160/25.4,5.35))
a = fig.add_axes([.16,.665,.81,.315])
a.plot(r,[100*(x/y-1) for x,y in zip(v,u,strict=True)],color=ink,marker="o",ms=4.8)
a.set(xlim=(2.1,6.1),ylim=(2.05,5.65),xlabel=r"$R$ (kpc)",ylabel=r"$100(V_c/V_{\rm rot}-1)$ (%)")
a.xaxis.set_major_locator(MultipleLocator(.5))
a.set_yticks([2.5,3.5,4.5,5.5])
a.text(.035,.83,"DDO 154     Pressure correction",transform=a.transAxes)
a.tick_params(top=True,right=True)
a.grid(axis="y",lw=.4,alpha=.35)
for j,(cov,title) in enumerate([("diagonal","Independent errors"),("exponential_1kpc","Correlated errors")]):
    ax = fig.add_axes([.205+j*.382,.111,.382,.398])
    ax.axvline(0,color="#585858",lw=.85,ls="--")
    ax.text(.055,.89,title,transform=ax.transAxes)
    groups = [(.2,"sparc_m_l_0p5"),(.2,"zhang_photometry"),(.65,"sparc_m_l_0p5"),(.65,"zhang_photometry")]
    for i,(h,anchor) in enumerate(groups):
        rows = [s for s in data["settings"] if s["height_kpc"]==h]
        assert len(rows)==4
        for k,s in enumerate(rows):
            x = []
            for key in ("rotation_fixed_cov","circular"):
                m = s["scores"][key][anchor][cov]["free_scale"]
                x.append(m["nominal_nfw"]-m["qumond"])
            y = 3-i+(1.5-k)*.128
            ax.plot(x,[y,y],lw=.65,color="#b0b7bd")
            for z,c,marker in zip(x,(blue,red),("o","s")):
                ax.plot(z,y,marker,color=c,ms=3.3,mew=0)
    ax.set(xlim=(-1.65,.44),ylim=(-1.22,4.35),xticks=[-1.5,-1,-.5,0])
    ax.set_yticks([3,2,1,0],["SPARC   0.20","Zhang   0.20","SPARC   0.65","Zhang   0.65"])
    ax.tick_params(axis="y",labelleft=j==0,right=True)
    ax.tick_params(axis="x",top=True)
    if not j:
        ax.plot(-1.48,-.8,"o",ms=5,color=blue)
        ax.text(-1.33,-.8,"Rotation",va="center")
    else:
        ax.plot(-1.48,-.8,"s",ms=5,color=red)
        ax.text(-1.33,-.8,"Circular speed",va="center")
fig.text(.587,.017,r"$D_{\rm shape,NFW}-D_{\rm shape,Q}$",ha="center")
fig.savefig(sys.argv[1]+".pdf",metadata={"CreationDate":None})
