"""Native rotation versus reconstructed gravity. All cuts apply separately to every ring."""
import sys
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0,".")
from native import write,SI

with open("rings.csv") as f:
    raw = list(csv.DictReader(f))
assert len(raw)>0
labels = ("m11i","m11e")
rows,summary = [],[]
plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"axes.linewidth":.75})
fig,axes = plt.subplots(2,2,figsize=(8.1,5.65),sharex=True,sharey="row",
                        gridspec_kw=dict(hspace=0,wspace=0))
fig.subplots_adjust(left=.103,bottom=.115,top=.98,right=.985)
for j,halo in enumerate(labels):
    group = [r for r in raw if r["halo"]==halo]
    def select(n,L,width=.25):
        chosen = [r for r in group if int(r["n"])==n and float(r["L_kpc"])==L and float(r["filter_kpc"])==width]
        assert chosen
        return {k:np.array([float(v[k]) for v in chosen]) for k in chosen[0] if k!="halo"}
    fine = select(512,64)
    mid,coarse,wide,bare = select(256,64),select(128,64),select(384,96),select(256,64,0.)
    radius = fine["R_kpc"]
    assert (np.diff(radius)>0).all()
    for level in (coarse,mid,wide,bare):
        for k in ("R_kpc","vphi","vr","neff","weight","sigma_phi"):
            np.testing.assert_array_equal(fine[k],level[k])
    keys = ["g_bar","g_total","g_Q"]
    def change(a,b):
        return np.max([np.abs(a[key]/b[key]-1) for key in keys],axis=0)
    resolution,box = change(mid,fine),change(wide,mid)
    gaussian = change(bare,mid)
    old = change(coarse,mid)
    inward = np.logical_and.reduce([v[k]>0 for v in (mid,fine,wide) for k in keys])
    stable = inward & (resolution<.05) & (box<.05)
    sample = stable & (fine["neff"]>=100) & (fine["vphi"]>0)
    def speed(k):
        g = fine["g_"+k]
        return np.sign(g)*np.sqrt(radius*np.abs(g)/SI)
    b,c,q = map(speed,("bar","total","Q"))
    gas = fine["vphi"]
    for ix,r in enumerate(radius):
        rows.append(dict(halo=halo,R=r,coarse=old[ix],resolution=resolution[ix],boundary=box[ix],
                         filter_change=gaussian[ix],stable=int(stable[ix]),use=int(sample[ix]),
                         vbar=b[ix],v_total=c[ix],v_Q=q[ix],vrot=gas[ix],vr=fine["vr"][ix],
                         neff=fine["neff"][ix],gbar=fine["g_bar"][ix],gtotal=fine["g_total"][ix],
                         gQ=fine["g_Q"][ix],grot=fine["g_rot"][ix]))
    for extra,title in ((True,"primary"),(gaussian<.05,"filter"),(fine["neff"]>=500,"count500"),
                        ((resolution<.02)&(box<.02),"two_percent")):
        mask = sample & extra
        record = dict(halo=halo,selection=title,total=len(radius),stable=stable.sum(),rings=mask.sum(),
                      tilt5=fine["tilt5_deg"][0],tilt15=fine["tilt15_deg"][0])
        def median(x):
            return np.median(x[mask]) if mask.any() else ""
        def rms(x):
            return np.sqrt(np.mean(x[mask]**2)) if mask.any() else ""
        def ratio(a,d):
            return np.median(np.log10(a[mask]/d[mask])) if mask.any() else ""
        record.update(radii=" ".join(map(str,radius[mask])),gas_minus_total=median(gas-c),
                      gas_minus_Q=median(gas-q),Q_minus_total=median(q-c),
                      rms_gas_total=rms(gas-c),rms_gas_Q=rms(gas-q),rms_Q_total=rms(q-c),
                      radial_rms=rms(fine["vr"]),median_sigma=median(fine["sigma_phi"]),
                      median_az_scatter=median(fine["az_std_total"]/fine["g_total"]),
                      log_rotation_total=ratio(fine["g_rot"],fine["g_total"]),
                      log_rotation_Q=ratio(fine["g_rot"],fine["g_Q"]),
                      log_Q_total=ratio(fine["g_Q"],fine["g_total"]),
                      log_rotation_bar=ratio(fine["g_rot"],fine["g_bar"]))
        summary.append(record)
    ax,lower = axes[:,j]
    ax.text(.045,.935,halo,weight="bold",transform=ax.transAxes,va="top")
    for arr,color,style,label in [(c,"#194c83","-","Total"),(q,"#bb4d18","--","QUMOND"),
                                  (b,"#168471",":","Baryons")]:
        ax.plot(radius,arr,color=color,lw=1.7,ls=style,label=label)
    ax.plot(radius,gas,"o",color="#222222",ms=3.6,label="Gas")
    lower.axhline(0,color=".6",lw=.8)
    for arr,color,style,label in [(gas-c,"#194c83","-","Gas − total"),(gas-q,"#bb4d18","--","Gas − QUMOND")]:
        lower.plot(radius,arr,color=color,lw=1.45,ls=style,label=label)
    for panel in (ax,lower):
        for r in radius[~sample]:
            panel.axvspan(r-.25,r+.25,color=".93",lw=0,zorder=-3)
        panel.tick_params(direction="in",top=True,right=True)
        panel.set_xlim(.45,10.55)
        panel.set_xticks([2,4,6,8,10])
    lower.set_xlabel("Radius (kpc)")
    if j==0:
        ax.set_ylabel("Speed (km/s)")
        lower.set_ylabel("Speed difference (km/s)")
for k in (0,1):
    a,b = axes[k,0].get_ylim()
    axes[k,0].set_ylim(a,b+.39*(b-a))
    axes[k,1].legend(loc="upper right",frameon=False,ncol=2 if k==0 else 1,handlelength=2,
                     columnspacing=1.,borderpad=.15)
write("selection",rows)
write("summary",summary)
fig.savefig("rotation.pdf")
fig.savefig("rotation.png",dpi=160)
print("NATIVE_RAR_VERIFIED")
