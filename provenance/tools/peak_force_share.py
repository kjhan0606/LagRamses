"""Check force contrasts at two radii using the eight source/force/weight combinations."""
import csv
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def matches(x, dex):
    low = np.minimum(x[:,8], x[:,9])
    high = np.maximum(x[:,8], x[:,9])
    return (low > 0) & (high <= low * 10**dex)


def contributions(x):
    v,a,b,ab,c,ac,bc,abc = x[:,:8].T
    both_ab = ab-a-b+v
    both_ac = ac-a-c+v
    both_bc = bc-b-c+v
    third = (abc-ab-ac-bc+a+b+c-v)/3
    return np.column_stack([a-v+(both_ab+both_ac)/2+third,
                            b-v+(both_ab+both_bc)/2+third,
                            c-v+(both_ac+both_bc)/2+third])


names = ["random","l_initial","q_initial","q_late"]
labels = ["Random",r"Initial $\Lambda$CDM peaks","Initial QUMOND peaks",r"$z\simeq9$ QUMOND peaks"]
with open("positions.tsv") as f:
    groups = np.array([row["group"] for row in csv.DictReader(f,delimiter="\t")])
with open("groups.csv") as f:
    old = {(row["group"],int(row["radius"]),int(row["matched"])):row for row in csv.DictReader(f)}
with np.load("states.npz", allow_pickle=False) as z:
    states = {r:z[f"r{r}"] for r in [2,4]}
    for r,x in states.items():
        assert x.shape == (len(groups),16) and np.isfinite(x).all()
        np.testing.assert_array_equal(matches(x,.03),z[f"match{r}"])
        np.testing.assert_allclose(x[:,10]-x[:,8],x[:,11]-x[:,9],rtol=1e-11,atol=1e-11)

rows = []
joint = {d:matches(states[2],d)&matches(states[4],d) for d in [.03,.10]}
for name in names:
    mask = groups == name
    for r in states:
        x = states[r][mask]
        base = old[name,r,0]
        n = int(matches(x,.03).sum())
        assert n == int(old[name,r,1]["n"]) and len(x) == int(base["n"])
        delta = x[:,7]-x[:,0]
        phi = contributions(x)
        np.testing.assert_allclose(phi.sum(axis=1),delta,atol=1e-11,rtol=1e-12)
        projections = delta@phi/(delta@delta)
        np.testing.assert_allclose(projections,[float(base[t+"_projection"]) for t in
                                   ("gas","gravity","weight")],atol=1e-12,rtol=1e-11)
        left,right = x[:,2]-x[:,0],x[:,7]-x[:,5]
        opposite = int(np.sum(left*right<0))
        assert opposite == int(base["fixed_opposite"])
        vl, vq = x[:,12]-x[:,10],x[:,13]-x[:,11]
        dv = x[:,13]-x[:,10]
        gv = (vl+vq)/2
        sv = ((x[:,11]-x[:,10])+(x[:,13]-x[:,12]))/2
        np.testing.assert_allclose(gv+sv,dv,atol=1e-11,rtol=1e-12)
        rows.append(dict(group=name,r=r,n=len(x),inward_both=int(np.sum(np.min(x[:,8:10],axis=1)>0)),
                         match03=n,joint03=int(sum(joint[.03][mask])),match10=int(sum(matches(x,.1))),
                         joint10=int(sum(joint[.1][mask])),opposite=opposite,
                         opposite_volume=int(sum(vl*vq<0)),gravity=projections[1],
                         gravity_volume=dv@gv/(dv@dv),gas_volume=dv@sv/(dv@dv),
                         gravity_first_volume=dv@vl/(dv@dv),gravity_last_volume=dv@vq/(dv@dv)))
with open("checks.csv","x") as f:
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"axes.linewidth":.8})
fig,axs = plt.subplots(1,2,figsize=(8.5,3.35),sharey=True)
fig.subplots_adjust(left=.235,right=.985,bottom=.17,top=.97,wspace=0)
for ax,r in zip(axs,states):
    ax.set(xlim=(-5,105),ylim=(-.5,4.45),xticks=[0,25,50,75,100],
           yticks=[3,2,1,0],yticklabels=labels,xlabel=r"Projection on $\Delta$ (%)")
    ax.tick_params(direction="in",top=True,right=True)
    ax.axvline(50,color="#b3bbc5",lw=.8,ls=":",ymax=.79)
    ax.text(.5,.95,rf"$R={r}\,\Delta x$",transform=ax.transAxes,ha="center",va="top")
    for i,name in enumerate(names):
        record = old[name,r,0]
        for key,offset,color,symbol,label in [("gas",.11,"#087567","s","Gas source"),
                                               ("gravity",-.11,"#964811","o","Gravity + DM")]:
            lo,v,hi = [100*float(record[key+"_"+k]) for k in ("low","projection","high")]
            assert -5<lo<=v<=hi<105
            y = 3-i+offset
            ax.plot([lo,hi],[y,y],color=color,lw=1.5,marker="|")
            ax.plot(v,y,color=color,marker=symbol,ms=5,ls="none",label=label if i==0 else None)
    ax.legend(loc="upper center",bbox_to_anchor=(.5,.89),frameon=False,ncol=2,
              handletextpad=.3,columnspacing=.7,handlelength=1.1)
fig.savefig("terms.pdf")
fig.savefig("terms.png",dpi=155)
print(json.dumps(dict(rows=len(rows),joint03={x["group"]:x["joint03"] for x in rows},
                      joint10={x["group"]:x["joint10"] for x in rows}),indent=2))
