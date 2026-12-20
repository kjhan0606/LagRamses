"""Compare absolute first harmonics of projected mock velocity fields."""
import csv
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.spatial.distance import cdist


def write(name, records):
    with open(name+".csv", "x") as f:
        w = csv.DictWriter(f,list(records[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def groups(tab, ii, mode):
    n = {"paired":10,"disc":7,"free":0}[mode]
    names = tab.dtype.names[:n]
    assert names == ("gal","task","inc","gas","light","ml","mesh","width","u","v")[:n]
    out = {}
    for i in ii:
        key = tuple(tab[i][f] for f in names)
        out.setdefault(key,[]).append(i)
    return {k:np.array(v) for k,v in out.items()}


def distances(tab,q,h,mode):
    first = groups(tab,q,mode)
    second = groups(tab,h,mode)
    assert first.keys()==second.keys()
    matched = np.full(len(tab),-1)
    shape = np.inf
    pairs = 0
    for k,index in first.items():
        halo = second[k]
        for start in range(0,len(index),128):
            query = index[start:start+128]
            m = cdist(los[query],los[halo],"chebyshev")
            matched[query] = halo[np.argmin(m,axis=1)]
            pairs += m.size
            shape = min(shape, .5*cdist(ratios[query],ratios[halo],"chebyshev").min())
    assert min(matched[q])>=0
    return matched[q],shape,pairs


with open("closest.csv") as f:
    previous = {(int(t["gal"]),t["law"],t["mode"]):t for t in csv.DictReader(f) if t["bound"]=="2"}
trial = np.load("trials.npz",allow_pickle=False)
stats,examples,counts = [],[],[]
colors = ["#ad4212","#594691"]
fig,axes = plt.subplots(1,2,figsize=(8.2,3.95),sharey=True)
fig.subplots_adjust(left=.095,right=.98,bottom=.18,top=.99,wspace=0)
curves = {}
max_err = 0.
for gal,ax in zip((47,133),axes):
    allrows = trial["data"]
    tab = allrows[allrows["gal"]==gal]
    a = trial["angles"+str(gal)]
    vel = trial["speeds"+str(gal)]
    assert vel.shape==(len(tab),len(a)) and np.all(vel>0)
    los = vel*np.sin(np.deg2rad(tab["inc"][:,None]))
    l,r = np.triu_indices(len(a),1)
    ratios = np.log(los[:,l]/los[:,r])
    fine = (tab["mesh"]=="fine") & (tab["ml"]==(1 if gal==47 else .5))
    if gal==47:
        fine &= (tab["inc"]==37.4)
    for sample,mask in (("full",np.ones(len(tab),bool)),("reference",fine)):
        q = np.flatnonzero(mask & (tab["law"]=="vq"))
        assert len(q) == ({"full":{47:800,133:7200},"reference":{47:100,133:800}}[sample][gal])
        for color,law in zip(colors,("fire","core_fixed")):
            h = np.flatnonzero(mask & (tab["law"]==law))
            last = np.inf
            for mode,style in zip(("paired","disc","free"),("-","--",":")):
                matched,shape,pairs = distances(tab,q,h,mode)
                if sample=="full":
                    old = previous.pop((gal,law,mode))
                    max_err = max(max_err,abs(float(old["log_error"])-shape))
                    assert max_err<1.e-12 and pairs==int(old["pairs"])
                diff = abs(los[q]-los[matched])
                err = diff.max(axis=1)
                assert np.all(err<=last+1.e-10)
                last = err
                j = np.argmin(err)
                iq,ih = q[j],matched[j]
                tag = dict(gal=gal,sample=sample,law=law,mode=mode)
                stats.append(dict(**tag,n=len(q),minimum=min(err),median=np.median(err),maximum=max(err),
                                  within05=sum(err<=.5),within1=sum(err<=1),within2=sum(err<=2),
                                  shape_pct=100*np.expm1(shape),q=iq,h=ih))
                for kind,idx in (("q",iq),("h",ih)):
                    meta = {k:tab[idx][k] for k in tab.dtype.names[1:11]}
                    for angle, value in zip(a,los[idx],strict=True):
                        examples.append(dict(**tag,model=kind,index=idx,**meta,
                                             arcsec=angle,velocity=value))
                if sample=="full":
                    x = np.sort(err)
                    pct = np.arange(1,len(x)+1)/len(x)*100.
                    curves[(gal,law,mode)] = (x,pct,color,style)
                    for cutoff in np.arange(0.,np.ceil(max(x)*10)/10+.05,.1):
                        counts.append(dict(**tag,tolerance=round(cutoff,1),count=np.searchsorted(x,round(cutoff,1),side="right"),n=len(x)))
    ax.text(.045,.94,"DDO "+str(gal),transform=ax.transAxes,fontsize=10,weight="bold",va="center")
assert not previous
right = np.ceil(max(x[-1] for x,_,_,_ in curves.values()))+.5
for gal,ax in zip((47,133),axes):
    for (g,law,mode),(x,pct,color,style) in curves.items():
        if g==gal:
            ax.step(np.r_[0.,x,right],np.r_[0.,pct,100.],where="post",lw=1.7,ls=style,color=color)
    ax.set(xlim=(0,right),ylim=(-3,141),yticks=[0,25,50,75,100],
           xlabel=r"Maximum difference in $V_{\rm los}$ (km s$^{-1}$)")
    ax.tick_params(direction="in",top=True,right=True)
    ax.grid(axis="y",color=".90",lw=.6)
axes[0].set_ylabel("QUMOND cases matched (%)")
axes[0].legend([Line2D([],[],color=c) for c in colors],["FIRE-2","Burkert"],loc="upper center",
               bbox_to_anchor=(.5,.89),frameon=False,ncol=2,fontsize=10)
axes[1].legend([Line2D([],[],ls=s,color=".2") for s in ("-","--",":")],
               ["All shared","Disc shared","Free"],loc="upper center",bbox_to_anchor=(.5,.89),
               frameon=False,ncol=3,fontsize=10,columnspacing=.85,handlelength=1.7,handletextpad=.4)
fig.savefig("absolute.pdf")
fig.savefig("absolute.png",dpi=165)
write("offsets",stats)
write("examples",examples)
write("counts",counts)
print(json.dumps(dict(shape_error=max_err,samples=len(stats)),indent=2))
