"""Compare minimum density mismatch and age-matched differences by deprojection."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))
views=read("views")
assert [int(v["view"]) for v in views]==list(range(10))
scores=read("scores")
assert len(scores)==27360
groups={}
for r in scores:
    key=int(r["view"]),r["gas"],r["subset"],r["law"]
    track=groups.setdefault(key,{}).setdefault((float(r["ds"]),float(r["dc"])),{})
    t=int(r["myr"])
    assert t not in track and np.isfinite(float(r["ratio"]))
    track[t]=float(r["ratio"])
assert len(groups)==180
times=np.arange(10,241,10)
def family(k,g,s,model):
    tracks=groups[k,g,s,model]
    assert len(tracks)==(1 if model=="qumond" else 9)
    assert all(sorted(h)==times.tolist() for h in tracks.values())
    return np.array([[h[t] for t in times] for h in tracks.values()]),list(tracks)

out=[]
for s in ("all","even","odd"):
    for g in ("natural","robust"):
        for k in range(10):
            q=family(k,g,s,"qumond")[0][0]
            for law in ("dc14","nfw"):
                h,offsets=family(k,g,s,law)
                j,b=np.unravel_index(h.argmin(),h.shape)
                a=q.argmin()
                same=h.min(0)-q
                out.append(dict(view=k,gas=g,subset=s,law=law,q=q[a],q_myr=times[a],
                                halo=h[j,b],halo_myr=times[b],ds=offsets[j][0],dc=offsets[j][1],
                                delta=h[j,b]-q[a],same_age_min=same.min(),same_age_max=same.max(),
                                q_lower_at_equal_age=int(sum(same>0))))
with open("comparison.csv","x",newline="") as f:
    w=csv.DictWriter(f,fieldnames=out[0],lineterminator="\n")
    w.writeheader()
    w.writerows(out)
plt.rcParams.update({"font.family":"STIXGeneral","font.size":11,"pdf.fonttype":42,
                     "ytick.direction":"in","xtick.direction":"in"})
fig,axes=plt.subplots(1,3,figsize=(10,5),sharex=True,sharey=True,gridspec_kw={"wspace":0})
labels=["%s    %.1f°    %d°"%("P3" if r["origin"]=="p3" else "Iorio",float(r["inclination"]),int(float(r["pa"]))) for r in views]
limit=max(.05,max(abs(r["delta"]) for r in out)*1.16)
for ax,s,title in zip(axes,("all","even","odd"),("All modes","Even modes","Odd modes")):
    ax.axvline(0,color=".5",lw=.7,ymax=.76)
    ax.axhline(8.5,lw=.7,color=".5")
    ax.text(.05,.95,title,transform=ax.transAxes)
    for law,c,marker in (("dc14","#0073aa","o"),("nfw","#bd4f00","s")):
        for g,edge in (("natural",False),("robust",True)):
            block=[r for r in out if r["subset"]==s and r["gas"]==g and r["law"]==law]
            y=np.arange(10)+(.15 if law=="nfw" else -.15)
            x=np.array([r["delta"] for r in block])
            print(s,law,g,"P3",min(x[:9]),max(x[:9]),"Iorio",x[9],"Q lower",sum(x>0))
            ax.plot(x,y,linestyle="none",marker=marker,ms=5,mec=c,mfc="none" if edge else c,
                    label=law.upper()+" "+g)
    ax.legend(loc="upper left",bbox_to_anchor=(0,.936),ncol=2,frameon=False,handletextpad=.25,
              handlelength=.8,columnspacing=.55,borderpad=.15,labelspacing=.2)
    ax.set_yticks(np.arange(10),labels)
    ax.tick_params(top=True,right=True)
    ax.set_ylim(9.65,-3.5)
    ax.set_xlim(-limit,limit)
    ax.set_xlabel("Halo minimum − QUMOND minimum")
    ax.grid(axis="y",color=".89",lw=.45)
    ax.set_axisbelow(True)
fig.subplots_adjust(left=.166,right=.989,bottom=.135,top=.98)
for ext in ("pdf","png"):
    fig.savefig("grid."+ext,dpi=145)
