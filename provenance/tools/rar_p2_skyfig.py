"""Compare real and matched coarse brightness with the same probe and masks."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

with open("transfer.csv") as f:
    table = list(csv.DictReader(f))
names = ["NGC4808","PGC045650","NGC5054"]
nt = [0,1,4,8]
data = {}
for r in table:
    key = (r["s4g"],r["source"],r["scheme"],float(r["coverage_min"]),float(r["turn"]),int(r["iteration"]))
    assert key not in data
    data[key] = float(r["rms_kms"]),100*float(r["coarse_residual"])
assert len(data) == len(names)*2*2*2*3*4
summary = []
for name in names:
    for source in ("observed","matched"):
        for scheme in ("free","annular"):
            pairs = []
            for fraction in (.5,.8):
                for turn in (.5,1.,2.):
                    a,b = [data[name,source,scheme,fraction,turn,k] for k in (1,8)]
                    pairs.append(np.subtract(b,a))
                    np.testing.assert_allclose(data[name,source,scheme,fraction,turn,0][0],
                                               data[name,"matched","free",fraction,turn,0][0])
            d,e = np.array(pairs).T
            summary.append(dict(name=name,source=source,scheme=scheme,n=len(d),
                worse_velocity=int((d>0).sum()),better_map=int((e<0).sum()),
                min_delta_kms=d.min(),max_delta_kms=d.max()))
with open("changes.csv","x",newline="") as f:
    w = csv.DictWriter(f,list(summary[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(summary)

plt.rcParams.update({"font.size":10,"axes.linewidth":.7,"pdf.fonttype":42})
fig,axes = plt.subplots(2,3,figsize=(8.4,4.65),sharex=True,sharey="row",
                       gridspec_kw=dict(hspace=0,wspace=0))
fig.subplots_adjust(left=.098,right=.986,top=.975,bottom=.132)
for j,name in enumerate(names):
    a,b = axes[:,j]
    a.text(.5,.94,["NGC 4808","PGC 045650","NGC 5054"][j],
           transform=a.transAxes,ha="center",va="top")
    for source,fmt,color,label in (("observed","o-","#ac4708","Observed 30″"),
                                   ("matched","s--","#066589","Smoothed 12″")):
        v,e = np.array([data[name,source,"free",.5,1.,k] for k in nt]).T
        for ax,y in ((a,e),(b,v)):
            ax.plot(nt,y,fmt,ms=4.6,mfc="white" if source=="matched" else color,
                    color=color,lw=1.4,label=label)
    a.set_ylim(0,62)
    a.set_yticks([10,20,30,40,50])
    b.set_ylim(0,3.15)
    b.set_yticks([.5,1.,1.5,2.,2.5,3.])
    for ax in (a,b):
        ax.tick_params(direction="in",top=True,right=True)
        ax.set_xlim(-.55,8.55)
        ax.set_xticks(nt)
    if j==0:
        a.set_ylabel("Map residual (%)")
        b.set_ylabel("Probe RMS (km/s)")
        b.legend(loc="upper right",frameon=False,handlelength=1.55,handletextpad=.36)
axes[1,1].set_xlabel("Brightness updates")
for ext in ["pdf","png"]:
    fig.savefig("transfer."+ext,dpi=170)
print("PAIRED_MAP_FIGURE_VERIFIED")
