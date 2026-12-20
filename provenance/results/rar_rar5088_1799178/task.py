"""Compare NGC 5088 accelerations with the empirical RAR and check paired halo draws."""
import itertools
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rar_p2_s4g_force import (target, NAME, F10, ARCSEC, KPC_M, contrasts, stats, N, DRAWS,
                              FlatLambdaCDM, H, OM, OB, distance_draws, halo_draws, nfw_speed_squared,
                              read, write)

def load(name):
    return read(Path(name+".csv"))


src = target("merged_audit")[NAME]
cat, = [r for r in load("s4g") if r["object"]=="NGC5088"]
sini = {r["key"]:np.sin(np.deg2rad(float(r["inclination_deg"]))) for r in load("geometry")}
da,_,_ = distance_draws(src,{"group_pgc":""},{},np.random.default_rng(5088),
                         FlatLambdaCDM(H0=100*H,Om0=OM,Ob0=OB),{})
logm,_,abundance = np.loadtxt("hmf.csv",delimiter=",",skiprows=1).T
angles = (np.arange(N)+.5)*float(src["beam_major_arcsec"])
radius = da[:,None]*1000*angles/ARCSEC
mat = contrasts(angles)
grav = load("gravity")
pairs = load("contrasts")
cols = ["key","ml","variant","mesh"]
group = lambda row: tuple(row[k] for k in cols)
summary, match = [], []
fig,axes = plt.subplots(1,2,sharey=True,figsize=(10.5,4.35))
fig.subplots_adjust(left=.095,right=.985,bottom=.16,top=.98,wspace=0)
for ax,ml in zip(axes,(.5,.7)):
    rng = np.random.default_rng(50881)
    mstar = ml*3631*10**(-.4*float(cat["mag1"]))/F10*(da*1.e5)**2
    halo,_ = halo_draws(mstar,logm,abundance,rng,.15)
    c = 10**(.905-.101*np.log10(halo*H/1.e12)+.11*rng.standard_normal(DRAWS))
    dark,_ = nfw_speed_squared(halo,c,radius)
    fields = {}
    for ids,chunk in itertools.groupby([r for r in grav if r["ml"]==str(ml)],group):
        records = list(chunk)
        key = ids[0]
        base = dict(zip(cols,ids))
        gb,gq = [np.array([float(r[col]) for r in records]) for col in ("gb","gq")]
        gn = gb+dark*1.e6/(radius*KPC_M)
        assert len(records)==10 and gn.shape==(4096,10)
        for a,col in ((gn,"nlos"),(gq,"qlos")):
            v = np.sqrt(a*radius*KPC_M/1.e6)*sini[key]
            np.testing.assert_allclose(np.median(v,axis=0),[float(r[col]) for r in records],atol=1.e-9)
        ref = gb/(-np.expm1(-np.sqrt(gb/1.2e-10)))
        dq,dn = np.log10(gq/ref),np.log10(gn/ref)
        model = dq-dn
        np.testing.assert_allclose(np.median(model@mat.T,axis=0),
                                   [float(r["gap_p50"]) for r in pairs if group(r)==ids],atol=1.e-12)
        if ids[2:]==("main","base"):
            fields[key] = (dq,np.percentile(dn,[16,50,84],axis=0))
        for j,r in enumerate(records):
            summary.append(dict(**base,ring=j+1,arcsec=angles[j],gbar=gb[j],gref=ref[j],
                                dq=dq[j],change_q=dq[j]-fields["P3"][0][j],
                                **stats("dn",dn[:,j]),**stats("difference",model[:,j]),
                                q_gt_n=np.mean(model[:,j]>0)))
        logs = abs(np.log10(gb[:,None]/gb[None,:]))
        for spacing in (1,2):
            i,j = np.triu_indices(len(gb),spacing)
            k = np.argmin(logs[i,j])
            match.append(dict(**base,min_spacing=spacing,min_dex=logs[i[k],j[k]],first=i[k]+1,
                              second=j[k]+1,n_within_003=np.sum(logs[i,j]<=.03)))
    ax.axhline(0.,color=".4",ls=":",lw=1)
    for k,label,color,ls in [("P3","S4G","#8c4c1b","--"),("IR1","Outer IR","#0a577f","-")]:
        q,(low,median,high) = fields[k]
        ax.fill_between(angles,low,high,color=color,alpha=.12)
        ax.plot(angles,median,ls=ls,color=color,marker="s",ms=4,label="NFW, "+label)
        ax.plot(angles,q,ls=ls,color=color,marker="o",mfc="white",ms=5,label="QUMOND, "+label)
    ax.text(.5,.965,"Stellar M/L = "+str(ml),ha="center",va="top",transform=ax.transAxes)
    ax.legend(frameon=False,fontsize=11,ncol=2,columnspacing=.9,loc="upper center",
              bbox_to_anchor=(.5,.90),handletextpad=.4)
    ax.set(xlim=(0,120),xticks=[10,30,50,70,90,110],xlabel="Radius (arcsec)")
    ax.tick_params(direction="in",top=True,right=True)
low,high = axes[0].get_ylim()
axes[0].set_ylim(low,high+.42*(high-low))
axes[0].set_ylabel(r"$\log_{10}(g_{\rm model}/g_{\rm RAR})$")
fig.savefig("residuals.png",dpi=140)
fig.savefig("residuals.pdf")
assert len(summary)==400 and len(match)==80
write("rar.csv",summary)
write("matched.csv",match)
print("RAR5088_VERIFIED")
