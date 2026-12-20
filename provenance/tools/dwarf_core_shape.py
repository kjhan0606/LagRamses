"""Fit only the inner and outer mean log accelerations, using QUMOND as target."""
import csv
import json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

G = 4.30091727003628e-6
K = 3.0856775814913673e19/1.e6


def read(file):
    return np.genfromtxt(file+".csv",names=True,delimiter=",",dtype=None,encoding="utf8")


def write(name, rows):
    with open(name+".csv","x") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def burkert(x):
    # M/(pi rho0 rc^3)
    return 2*np.log1p(x)+np.log1p(x*x)-2*np.arctan(x)


for x in np.geomspace(.005,100,23):
    ref = quad(lambda t:4*t*t/((1+t)*(1+t*t)),0,x,epsabs=1.e-16)[0]
    np.testing.assert_allclose(burkert(x),ref,rtol=1.e-9,atol=0)


def means(g,n):
    return np.array([np.mean(np.log10(t)) for t in (g[:n],g[-n:])])


def fit(b,q,n,profile,lo,hi):
    target = means(q,n)
    assert np.all(target>means(b,n))
    def inner(p):
        h = profile(p)
        assert min(h)>0
        h = h/np.mean(h)
        norm = brentq(lambda v: np.mean(np.log10(b[:n]+v*h[:n]))-target[0],0,1.e5)
        return norm*h
    def residual(p):
        return means(b+inner(p),n)[1]-target[1]
    ends = [residual(lo),residual(hi)]
    if ends[0]*ends[1] > 0:
        return None,None,ends
    p = brentq(residual,lo,hi,xtol=1.e-11)
    h = inner(p)
    np.testing.assert_allclose(means(b+h,n),target,atol=1.e-9,rtol=0)
    return p,h,ends


raw = read("profiles")
alltrials = read("trials")
def unique(t):
    return t[(t["host"]=="m11b")&(t["kind"]=="plane104")]
trials = unique(alltrials)
data = unique(raw)
assert len(trials)==168
keys = ("gal","task","inc","gas","light","mesh","ml")
anchors, curves = [], []
for t in trials:
    k = {key:t[key].item() for key in keys}
    d = data[np.logical_and.reduce([data[key]==v for key,v in k.items()])]
    r = d["r"]
    n = len(r)//3
    assert len(r)==(7 if k["gal"]==47 else 10) and min(np.diff(r))>0
    b,q = d["bar"]*1.e12,d["Q"]*1.e12
    np.testing.assert_allclose(np.diff(means(q,n))[0],t["Q"],atol=1.e-12)
    np.testing.assert_allclose(np.sqrt(q*K*1.e-12*r),d["vq"])
    assert np.all(q>b)
    # Fit an effective power law for the dark force and a Burkert density separately.
    p,h,pend = fit(b,q,n,lambda p:r**p,-2.,1.)
    c,g,cend = fit(b,q,n,lambda c:burkert(r/c)/r**2,.10,100.)
    row = dict(**k,eligible=int(t["eligible"]),score=t["Q"],cap=t["cap"],power=p,
               gamma=None if p is None else 1-p,core=c,rho0=None,core_low=cend[0],core_high=cend[1])
    if c is not None:
        rho = g*K*1.e-12*r**2/(G*np.pi*c**3*burkert(r/c))
        np.testing.assert_allclose(rho, np.full(len(r),rho.mean()),rtol=1.e-10)
        row["rho0"] = rho.mean()/1.e9  # Msun pc^-3
    speeds = {}
    for name,extra in (("power",h),("burkert",g)):
        if extra is None:
            row[name+"_middle"] = row[name+"_max"] = None
        else:
            v = np.sqrt((b+extra)*1.e-12*K*r)
            speeds[name] = v
            err = abs(v-d["vq"])
            row[name+"_middle"] = max(err[n:-n])
            row[name+"_max"] = max(err)
    anchors.append(row)
    for i,angle in enumerate(d["angle"]):
        curves.append(dict(**k,angle=angle,kpc=r[i],middle=int(n<=i<len(r)-n),vq=d["vq"][i],
                           power=speeds["power"][i] if h is not None else None,
                           burkert=speeds["burkert"][i] if g is not None else None))
write("anchors",anchors)
write("model",curves)


def bounds(rows,key):
    values = [s[key] for s in rows if s[key] is not None]
    return [min(values),max(values)] if values else None


report = {}
for gal in (47,133):
    for tag in ("eligible","reference"):
        chosen = [s for s in anchors if s["eligible"] and s["gal"]==gal]
        if tag=="reference":
            chosen = [s for s in chosen if s["mesh"]=="fine" and
                      ((gal==47 and s["inc"]==37.4) or (gal==133 and s["ml"]==.5))]
        report[f"{gal}_{tag}"] = dict(n=len(chosen),missing_power=sum(s["power"] is None for s in chosen),
            missing_core=sum(s["core"] is None for s in chosen),
            **{key:bounds(chosen,key) for key in
               ("power","gamma","core","rho0","power_middle","burkert_middle","burkert_max")})
print(json.dumps(report,allow_nan=False,indent=2))
