"""Compare the sign of the acceleration difference using linear combinations of speeds."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def table(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))

pred = [p for p in table("predictions") if p["mesh"]=="1024" and p["box"]=="64" and p["profile"]=="original"]
data = [x for x in table("observations") if x["corr"]=="diagonal"]
pairs = [p for p in table("pairs") if p["mesh"]=="1024"]
assert len(pred)==44 and len(data)==3 and len(pairs)==12
assert data[0]["data"]=="circular" and data[1]["data"]=="rotation"
plt.rcParams.update({"font.size":10,"axes.labelsize":10,"xtick.labelsize":10,"ytick.labelsize":10,
                     "font.family":"DejaVu Sans","pdf.fonttype":42})
fig,axs=plt.subplots(1,2,figsize=(8.0,4.45),sharex=False,sharey=True,gridspec_kw=dict(wspace=0))
fig.subplots_adjust(left=.238,right=.983,bottom=.152,top=.982)
blue,red,slate = "#146491","#bd4a21","#474550"
for j,ax in enumerate(axs):
    dv="dv"+str(j+1)
    ax.set_xlim(-11,6.1)
    ax.set_ylim(-1.35,8.9)
    ax.set_xticks([-10,-5,0,5] if j else [-10,-5,0])
    ax.axvline(0,color="#777777",linestyle="--",lw=.95,ymax=.86)
    ax.axhspan(1.5,5.5,color="#eff5f8",zorder=-5)
    ax.set_yticks(range(8),["Disc + NFW","Empirical RAR","",r"QUMOND, $\Upsilon_\star=0.7$",
                                r"QUMOND, $\Upsilon_\star=0.5$",r"QUMOND, $\Upsilon_\star=0.3$",
                                "Rotation only","Circular speed"])
    ax.text(.045,.94,r"DDO 154   "+["150″ and 240″","180″ and 270″"][j],ha="left",va="center",
            transform=ax.transAxes,fontsize=10,weight="bold")
    for y,row in zip([7,6],data[:2]):
        ax.errorbar(float(row[dv]),y,xerr=float(row["err"+str(j+1)]),fmt="D",ms=4.8,
                    color="black" if y==7 else "#737373",capthick=1.1,capsize=3,lw=1.35)
    haloes=[float(p[dv]) for p in pred if p["model"].startswith("nfw_")]
    assert len(haloes)==36
    ax.plot([min(haloes),max(haloes)],[0,0],color=slate,lw=1.2,zorder=2)
    ax.scatter(haloes,np.zeros(len(haloes)),s=11,color=slate,zorder=3)
    for h,off,color,marker in [("0.2",.125,blue,"o"),("0.65",-.125,red,"s")]:
        for name,y in [("empirical",1),("qumond",4)]:
            v,=[float(x[dv]) for x in pred if x["model"]==name and x["height"]==h]
            if y==1:
                ax.plot(v,y+off,marker,color=color,ms=5.5)
        for ml,y in [("0.3",5),("0.5",4),("0.7",3)]:
            row,=[x for x in pairs if x["height"]==h and x["ml"]==ml and int(x["inner"])==150+30*j]
            if ml=="0.5":
                np.testing.assert_allclose(float(row["dv"]),v,atol=2.e-8,rtol=0)
                np.testing.assert_allclose(float(row["observed"]),float(data[0][dv]),atol=2.e-8,rtol=0)
            ax.plot(float(row["dv"]),y+off,marker,mec=color,mfc=color if int(row["selected"]) else "white",ms=5.5,mew=1.25)
    ax.tick_params(direction="in",top=True,right=True)
    ax.plot(-10.2,4.72,"o",color=blue,ms=5.5)
    ax.text(-9.35,4.72,"0.20 kpc",va="center")
    ax.plot(-10.2,4.12,"s",color=red,ms=5.5)
    ax.text(-9.35,4.12,"0.65 kpc",va="center")
    ax.text(-10.55,2.01,"Open symbols fall outside 0.05 dex",ha="left",va="center",fontsize=10)
    ax.text(-10.5,-.85,"Falling",va="center",ha="left")
    ax.text(4.9,-.85,"Rising",va="center",ha="right")
fig.text(.61,.042,r"$V_{\rm out}-\sqrt{R_{\rm out}/R_{\rm in}}\,V_{\rm in}$  (km s$^{-1}$)",ha="center")
for fmt in ["pdf","png"]:
    fig.savefig("order."+fmt,dpi=180)
