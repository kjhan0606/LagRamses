"""Worst-case velocity rescaling for two fixed acceleration templates."""
import csv
from itertools import product
import numpy as np


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


def save(name,rows):
    with open(name+".csv","x",newline="") as stream:
        t = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        t.writeheader()
        t.writerows(rows)


def make_margin(nat, q, sign):
    # Positive values favour the intended label. Include cusps at zero variance.
    a, b = nat.mean(), q.mean()
    c, d = nat.std(), q.std()
    points = [-a, -b]
    if c != d:
        points.append((c*b-d*a)/(d-c))
    def worst(p):
        lo,hi = 2*np.log10(1-p),2*np.log10(1+p)
        x = np.array([lo,hi]+[s for s in points if lo<s<hi])
        return min(sign*(np.hypot(b+x,d)-np.hypot(a+x,c)))
    return worst


def tolerance(worst):
    if worst(0.) < 1.e-4:
        return -1.
    if worst(.1) >= 1.e-4:
        return .1
    lo,hi = 0.,.1
    for _ in range(34):
        mid = (lo+hi)/2
        if worst(mid) >= 1.e-4:
            lo = mid
        else:
            hi = mid
    assert worst(lo) >= 1.e-4 and worst(hi)<1.e-4
    return lo


def key(z):
    return z["host"],int(z["inc"]),float(z["beam"]),z["geometry"],int(z["az"])


def check():
    # Exercise both a smooth interior extremum and a cusp.
    for spread in (.01,0.):
        a = np.array([-spread,spread])
        b = np.array([-.02,.02])
        m = make_margin(a,b,-1)
        np.testing.assert_allclose(m(.1),spread-.02,atol=1.e-15)
    t = make_margin(np.zeros(14),np.full(14,.08),1.)
    np.testing.assert_allclose(tolerance(t),1-10**(-(.08-1.e-4)/4),atol=1.e-11,rtol=0.)


check()
old = {(key(z),z["target"]):z for z in read("views") if z["model"]=="thin" and z["metric"]=="absolute"}
assert len(old)==1296
levels = (0.,.005,.01,.02,.03,.05,.1)
hosts = ("m12i","m12f","m12m")
records = []
for j,host in enumerate(hosts):
    groups = {}
    for z in read("recovered"+str(j)):
        groups.setdefault(key(z),[]).append(z)
    assert len(groups)==144
    for k,block in groups.items():
        assert k[0]==host
        np.testing.assert_array_equal([float(z["r"]) for z in block],np.arange(7.25,14.,.5))
        def curve(col):
            return 2*np.log10([float(z[col]) for z in block])
        n, q = curve("thin_N"), curve("thin_Q")
        out = dict(host=host,inc=k[1],beam=k[2],geometry=k[3],az=k[4])
        for name,col,sign in (("native","injected_N",1.),("Q","injected_Q",-1.),("gas","gas",1.)):
            a = curve(col)
            worst = make_margin(a-n,a-q,sign)
            prev = old[k,name]
            diff = sign*(float(prev["Q"])-float(prev["native"]))
            np.testing.assert_allclose(worst(0),diff,atol=1.e-12,rtol=0.)
            assert (worst(0)>=1.e-4)==(prev["closer"]==("Q" if sign<0 else "native"))
            tol = tolerance(worst)
            # Check the analytic minimum against a direct scan of ring residuals.
            x = np.linspace(2*np.log10(.9),2*np.log10(1.1),501)[:,None]
            sq = np.sqrt(np.mean((a-q+x)**2,axis=1))
            sn = np.sqrt(np.mean((a-n+x)**2,axis=1))
            err = np.min(sign*(sq-sn))-worst(.1)
            assert -1.e-12<=err<=x[1,0]-x[0,0]+1.e-12
            assert all((worst(p)>=1.e-4)==(tol+1.e-11>=p) for p in levels)
            out[name] = tol
        out["both"] = min(out["native"],out["Q"])
        out["all_three"] = min(out["both"], out["gas"])
        records.append(out)
counts = []
for obj,inc,beam,geo in product((*hosts,"all"),(45,60,75),(.5,1.,2.),("light","true")):
    subset = [z for z in records if (obj=="all" or z["host"]==obj)
              and (z["inc"],z["beam"],z["geometry"])==(inc,beam,geo)]
    assert len(subset)==(24 if obj=="all" else 8)
    for p in levels:
        result = {k:sum(z[k]+1.e-11>=p for z in subset) for k in ("native","Q","both","gas","all_three")}
        counts.append(dict(host=obj,inc=inc,beam=beam,geometry=geo,error=p,n=len(subset),**result))
save("tolerances",records)
save("counts",counts)
print("MW_CALIBRATION_VERIFIED")
