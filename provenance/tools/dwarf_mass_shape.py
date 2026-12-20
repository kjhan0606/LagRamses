"""Hold dark mass inside each FIRE aperture fixed. Fit only the inner window."""
from pathlib import Path
import csv
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

G = 4.30091727003628e-6
K = 3.0856775814913673e19/1.e6


def read(name):
    return np.genfromtxt(name+".csv",names=True,delimiter=",",dtype=None,encoding="utf8")


def write(name,rows):
    with open(name+".csv","x") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def I(x):
    return np.log((1+x)**2*(1+x*x))-2*np.arctan(x)


def score(v,r):
    n = len(r)//3
    g = np.log10(v*v/r)
    return g[-n:].mean()-g[:n].mean()


def select(tab,key):
    return tab[np.logical_and.reduce([tab[k]==v for k,v in key.items()])]


def span(t,k):
    w = [x[k] for x in t]
    return [min(w),max(w)]


p, trials, anchors, model = [read(s) for s in ("profiles","trials","anchors","model")]
checks, preds = [], []
for host in ("m11b","m11q"):
    rec = json.loads(Path(host+".json").read_text())
    R = rec["r200m_approx_kpc"]
    M = rec["particles"]["dm"]["mass_inside"]
    assert rec["particles"]["coarse"]["closest_kpc"]>R
    for t in select(trials,dict(host=host,kind="plane104",eligible=1)):
        key = {k:t[k].item() for k in ("gal","task","inc","gas","light","ml","mesh")}
        a = select(anchors,key)
        assert len(a)==1
        c0,rho = a["core"][0],a["rho0"][0]*1.e9
        d = select(p,dict(**key,host=host,kind="plane104"))
        ref = select(model,key)
        r,b,q = d["r"],d["vb"]**2,d["vq"]
        n = len(r)//3
        np.testing.assert_array_equal(d["angle"],ref["angle"])
        np.testing.assert_allclose(score(q,r),t["Q"],atol=1.e-12)
        np.testing.assert_allclose(score(d["vh"],r),t["halo"],atol=1.e-12)
        # Reconstruct the free core and check whether a decreasing outer
        # density can add the missing mass without altering the measured field.
        m0 = np.pi*rho*c0**3*I(r/c0)
        v0 = np.sqrt(b+G*m0/r)
        np.testing.assert_allclose(v0,ref["burkert"],rtol=1.e-9)
        implied = np.pi*rho*c0**3*I(R/c0)
        edge = rho/((1+r[-1]/c0)*(1+(r[-1]/c0)**2))
        shell = (M-m0[-1])/(4*np.pi/3*(R**3-r[-1]**3))
        feasible = 0<=shell<=edge
        # Force a single Burkert form all the way to R, with one free radius.
        def velocity(c):
            return np.sqrt(b+G*M*I(r/c)/I(R/c)/r)
        def inner(c):
            return np.log10(velocity(c)[:n]/q[:n]).mean()
        assert inner(.1)>0>inner(100.)
        c = brentq(inner,.1,100.)
        v = velocity(c)
        np.testing.assert_allclose(inner(c),0.,atol=1.e-11)
        delta = abs(v-q)
        hdr = dict(**key,host=host)
        checks.append(dict(**hdr,aperture=R,mass=M,free_core=c0,extrapolated=implied/M,
                           shell_to_edge=shell/edge,feasible=int(feasible),fixed_core=c,
                           Q=t["Q"],fire=t["halo"],fixed=score(v,r),free=score(v0,r),
                           gap=score(v,r)-t["Q"],test=max(delta[n:]),middle=max(delta[n:-n]),
                           outer=max(delta[-n:]),last=v[-1]-q[-1],free_error=max(abs(v0[n:-n]-q[n:-n]))))
        for j,ang in enumerate(d["angle"]):
            preds.append(dict(**hdr,angle=ang,kpc=r[j],inner=int(j<n),vq=q[j],fire=d["vh"][j],
                              core_fixed=v[j],core_free=v0[j]))
assert len(checks)==176
write("checks",checks)
write("predictions",preds)
report = {}
fig,axes = plt.subplots(1,2,figsize=(9.3,3.8),sharey=True,sharex=True)
fig.subplots_adjust(wspace=0,left=.22,right=.98,bottom=.20,top=.96)
for gal,ax in zip((47,133),axes):
    group = [t for t in checks if t["gal"]==gal]
    for host in sorted(set(t["host"] for t in group)):
        for tag in ("full","reference"):
            z = [t for t in group if t["host"]==host]
            if tag=="reference":
                z = [t for t in z if t["mesh"]=="fine" and (t["inc"]==37.4 if gal==47 else t["ml"]==.5)]
            report[f"{gal}_{host}_{tag}"] = dict(n=len(z),outer_possible=sum(t["feasible"] for t in z),
                **{k:span(z,k) for k in ("extrapolated","shell_to_edge","fixed_core","fixed","gap",
                                          "middle","outer","last")})
    ax.axvline(0.,color=".72",lw=1.)
    ax.text(.05,.90,f"DDO {gal}",fontsize=11,transform=ax.transAxes)
    for k,y,color in (("Q",4,"#19599a"),("fire",3,"#a44220"),("fixed",2,"#17745a")):
        for host,offset,m in (("m11b",.11,"o"),("m11q",-.11,"s")):
            if host=="m11q" and (k=="Q" or gal==133):
                continue
            z = [t for t in group if t["host"]==host]
            ref = [t for t in z if t["mesh"]=="fine" and (t["inc"]==37.4 if gal==47 else t["ml"]==.5)]
            h = y+(offset if k!="Q" and gal==47 else 0.)
            ax.plot(span(z,k),[h,h],lw=1.5,c=color)
            ax.plot(span(ref,k),[h,h],lw=5,c=color,solid_capstyle="butt")
            ax.plot([np.median([t[k] for t in ref])],[h],marker=m,color=color,ms=5)
    ax.set_ylim(1.,4.95)
    ax.set_yticks([2,3,4],["Fixed mass core","FIRE-2 halo","QUMOND"],fontsize=11)
    ax.tick_params(direction="in",top=True,right=True)
    ax.set_xticks([-.1,-.05,0.,.05,.1,.15])
    ax.set_xlim(-.133,.181)
    ax.set_xlabel("Outer minus inner log acceleration (dex)",fontsize=11)
    ax.plot([],[],"ko",ms=5,label="m11b")
    if gal==47:
        ax.plot([],[],"ks",ms=5,label="m11q")
    ax.legend(loc="lower left",frameon=False,ncol=2,fontsize=11)
fig.savefig("shape.pdf")
fig.savefig("shape.png",dpi=150)
print(json.dumps(report,indent=2,allow_nan=False))
