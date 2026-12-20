"""Hold each donor halo fixed and change only the baryon model at the DDO radii."""
import csv
import json
import numpy as np
from scipy.interpolate import PchipInterpolator

K = 3.0856775814913673e13
hosts = ("m11b","m11c","m11d","m11e","m11h","m11i","m11q","m11v")
meshes = (512,256,384)


def rows(name):
    with open(name+".csv") as src:
        return list(csv.DictReader(src))


def vec(seq, name):
    return np.array([float(t[name]) for t in seq])


def write(name, data):
    with open(name+".csv","x") as out:
        w = csv.DictWriter(out,list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def contrast(x):
    if not np.all(x>0):
        return None
    n = len(x)//3
    y = np.log10(x)
    return y[-n:].mean()-y[:n].mean()


import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

native = rows("native")
swaps = rows("swaps")
rings = rows("rings")
key = ("gal","task","inc","gas","light","ml","mesh")
def index(t):
    return tuple(t[k] for k in key)


def select(table,**kw):
    return [t for t in table if all(str(t[k])==str(v) for k,v in kw.items())]


def interval(tab, f):
    return [float(func(vec(tab,f))) for func in (min,max)]


source = {}
for tag in ("core","m11c","m11q","m11v"):
    for t in rows(tag):
        source.setdefault((t.get("halo",tag),int(t["n"])),[]).append(
            [float(t.get("R",t.get("radius")))]+[float(t[k]) for k in ("bar","total","Q")])
discs = {}
for t in select(rows("profiles"),kind="plane104",host="m11b"):
    discs.setdefault(index(t),[]).append(t)
maps = select(swaps,kind="plane104",host="m11b")
assert len(maps)==160
matches, effects, result = [],[],{}
fig,axes = plt.subplots(1,2,figsize=(8.2,4.75),sharey=True)
fig.subplots_adjust(left=.117,right=.99,wspace=0,top=.989,bottom=.155)
host_order = ("m11b","m11q","m11d","m11e","m11h","m11i","m11c","m11v")
for gal,ax in zip((47,133),axes):
    n = select(native,gal=gal,mesh=512)
    assert len(n)==8 and all(t["eligible"]=="1" for t in n)
    pn = select(native,gal=gal,mesh="pchip")
    assert [t["host"] for t in pn]==[t["host"] for t in n]
    info = dict(gap=interval(n,"gap"),pchip=float(max(abs(vec(n,"gap")-vec(pn,"gap")))),
                gas=len([t for t in n if t["prograde"]=="1"]),
                outside=sum(int(t["prograde"]=="1" and
                    (float(t["rotation"])-float(t["Q"]))*(float(t["rotation"])-float(t["total"]))>0) for t in n))
    result[gal] = info
    for i,h in enumerate(host_order):
        sub = select(native,gal=gal,host=h)
        rr = select(rings,gal=gal,host=h)
        r = vec(rr,"r")
        curves = []
        for m in meshes:
            z = np.array(sorted(source[h,m]))
            fields = np.array([np.interp(r,z[:,0],col) for col in z[:,1:].T])
            b,l,q = fields
            assert min(l-b)>0 and min(q-b)>0
            curves.append(fields)
            rec, = select(sub,mesh=m)
            np.testing.assert_allclose([contrast(l),contrast(q),contrast(l-b)],
                                       [float(rec[k]) for k in ("total","Q","dm")],atol=1.e-12)
        b,l,q = curves[0]
        np.testing.assert_allclose(b,vec(rr,"bar"),rtol=1.e-12,atol=0)
        for t in select(maps,gal=gal):
            model = discs[index(t)]
            np.testing.assert_allclose(vec(model,"r"),r,rtol=1.e-12)
            target = vec(model,"bar")
            need = vec(model,"Q")-target
            assert min(need)>0
            delta = np.log10(target/np.array(curves)[:,0])
            offset = (delta.max()+delta.min())/2
            shape = np.max(abs(delta-offset))
            np.testing.assert_allclose(shape,.5*np.ptp(delta),atol=1.e-12)
            matches.append(dict(**{k:t[k] for k in key},reference=t["reference"],host=h,
                                original=int(h=="m11b" or (h=="m11q" and gal==47)),
                                maximum=np.max(abs(delta)),shape=shape,offset=offset,
                                fine=max(abs(delta[0])),mean=np.mean(delta[0]),
                                target_bar=contrast(target),native_bar=contrast(b),
                                dm=contrast(l-b),required=contrast(need),slope_gap=contrast(need)-contrast(l-b)))
        raw = select(swaps,host=h,gal=gal)
        y = 7-i
        ax.plot(interval(sub,"gap"),[y,y],lw=2,color="#135985")
        ax.plot(contrast(q)-contrast(l),y,"o",color="#135985",ms=5)
        if raw:
            aa = select(raw,kind="plane104")
            ref = select(aa,reference=1)
            def span(data,tag):
                for k in ("Q0","L0","Q1","L1","gap0","gap1","change","deltaQ","deltaL","dm","need1"):
                    low,high = interval(data,k)
                    effects.append(dict(gal=gal,host=h,sample=tag,field=k,low=low,high=high))
            span(aa,"all")
            span(ref,"reference")
            span(raw,"stress")
            ax.plot(interval(raw,"gap1"),[y-.20,y-.20],color="#bc4f16",lw=1.3)
            ax.plot(interval(ref,"gap1"),[y-.20,y-.20],color="#bc4f16",lw=5,solid_capstyle="round")
            ax.plot(float(aa[0]["gap0"]),y-.20,"s",mfc="white",mec="#135985",ms=5)
    for tag,s in (("all",select(matches,gal=gal)),("donors",select(matches,gal=gal,original=1)),
                  ("reference",select(matches,gal=gal,original=1,reference=1))):
        expected = {47:{"all":128,"donors":32,"reference":4},133:{"all":1152,"donors":144,"reference":16}}
        assert len(s)==expected[gal][tag]
        best = min(s,key=lambda t:t["maximum"])
        info[tag] = dict(n=len(s),minimum=best["maximum"],host=best["host"],shape=min(t["shape"] for t in s),
                         within03=sum(int(t["maximum"]<=.03) for t in s),
                         within10=sum(int(t["maximum"]<=.1) for t in s),
                         shape03=sum(int(t["shape"]<=.03) for t in s))
    info["mesh_gap"] = interval(select(native,gal=gal),"gap")
    info["dm"] = interval(n,"dm")
    ax.axvline(0.,color=".5",ls=":",lw=1,ymax=.795,zorder=0)
    ax.axhline(1.5,color=".75",ls="--",lw=.8)
    ax.set(xlim=(-.13,.23),ylim=(-.55,9.85),yticks=range(8),yticklabels=host_order[::-1],
           xticks=[-.1,-.05,0,.05,.10,.15,.20],xlabel=r"$S_{\rm QUMOND}-S_{\rm Newton+DM}$ (dex)")
    ax.tick_params(direction="in",top=True,right=True,labelsize=9)
    ax.text(.04,.95,"DDO "+str(gal)+" radii",transform=ax.transAxes,va="center",fontsize=10,weight="bold")
    ax.text(.96,.06,"MHD+",transform=ax.transAxes,ha="right",fontsize=10,color=".35")
axes[0].legend([Line2D([],[],color="#135985",marker="o",ms=5),
                Line2D([],[],color="#135985",ls="none",marker="s",mfc="white",ms=5)],
               ["Native grid","Native direct"],loc="upper center",bbox_to_anchor=(.5,.91),
               ncol=2,frameon=False,fontsize=10,handlelength=1.4,columnspacing=1)
axes[1].legend([Line2D([],[],color="#bc4f16",lw=w) for w in (1.3,5)],
               ["All swaps","Reference swaps"],loc="upper center",bbox_to_anchor=(.5,.91),
               ncol=2,frameon=False,fontsize=10,handlelength=1.4,columnspacing=1)
assert len(matches)==1280 and len(effects)==99
for t in effects:
    if t["field"]=="gap1":
        assert -.13<t["low"]<=t["high"]<.23
fig.savefig("comparison.png",dpi=160)
fig.savefig("comparison.pdf")
write("effects",effects)
write("matches",matches)
print(json.dumps(result,indent=2,allow_nan=False))
