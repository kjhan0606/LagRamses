"""Predict dimensionless acceleration contrasts before using the velocity tables."""
import csv
import json

import numpy as np
from numpy.polynomial import Polynomial

K = 3.0856775814913673e19/1.e6


def read(name):
    return np.genfromtxt(name+".csv", delimiter=",", names=True, dtype=None, encoding="utf8")


def write(name, rows):
    with open(name+".csv","x") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def cases():
    for j in range(6):
        rings = read(f"ring{j}")
        for row in read(f"mass{j}"):
            if row["window"]!="outer":
                continue
            t = rings[(rings["ml"]==row["ml"])&(rings["cells"]==row["cells"])]
            np.testing.assert_array_equal(t["arcsec"],np.arange(120,211,15))
            np.testing.assert_allclose(np.sqrt(t["q"]*t["r"]*K),t["vq"],rtol=1.e-6)
            assert np.all(t["inc"]==row["inc"]) and np.all(t["map"]==row["map"])
            attrs = dict(gal=47,task=j,inc=row["inc"],beam=row["beam"],gas=row["map"],
                         light="exponential",mesh="fine" if row["cells"]==512 else "base",
                         ml=row["ml"],mass=row["stars"])
            yield attrs,t["arcsec"],t["r"],t["bar"],t["q"]
    for j in range(12):
        with np.load(f"planes{j}.npz",allow_pickle=False) as data:
            angles = np.arange(66,166,11)
            ix = np.searchsorted(data["radii"],angles)
            np.testing.assert_array_equal(data["radii"][ix],angles)
            for row in read(f"checks{j}"):
                for k in ("ml","origin","pa"):
                    assert row[k]==data[k].item()
                args = [row[k] for k in ("light","gas","mesh")]
                np.testing.assert_allclose(data[args[0]+"_mass"],row["stellar_msun"])
                key = "_".join(args)+"_"
                b,q = [data[key+k+"_mean"][1,ix] for k in ("g","q")]
                attrs = dict(gal=133,task=j,inc=38.9,beam=24.62,gas=args[1],light=args[0],
                             mesh=args[2],ml=row["ml"],mass=row["stellar_msun"])
                yield attrs,angles,3500*angles*np.pi/648000,b,q


def score(g):
    n = len(g)//3
    y = np.log10(g)
    return y[-n:].mean()-y[:n].mean()


def envelope(b, h):
    # Log of a ratio of products of linear terms. Compactify beta in [0,infinity]
    # with x=beta/(1+beta), since the common 1-x denominator cancels.
    n = len(b)//3
    assert min(b)>0 and min(h)>0
    b = b/np.mean(b)
    h = h/np.mean(h)
    def product(indices):
        p = Polynomial([1.])
        for i in indices:
            p = p*Polynomial([b[i],h[i]-b[i]])
        return p
    u = product(range(-n,0))
    d = product(range(n))
    poly = u.deriv()*d-u*d.deriv()
    x = [0.,1.] + [z.real for z in poly.roots() if abs(z.imag)<1.e-7 and 0<z.real<1]
    v = [score((1-t)*b+t*h) for t in x]
    test = np.linspace(0,1,1001)[:,None]
    y = np.log10((1-test)*b+test*h)
    grid = y[:,-n:].mean(axis=1)-y[:,:n].mean(axis=1)
    assert min(v)<=grid.min()+1.e-12 and max(v)>=grid.max()-1.e-12
    return min(v), max(v)


dm = read("forces")
trials, profiles = [], []
for key,a,r,b,q in cases():
    gal = key["gal"]
    n = len(a)//3
    gap = (a[-n]-a[n-1])/key["beam"]
    assert min(b)>0 and min(q)>0
    vb, vq = np.sqrt(b*r*K), np.sqrt(q*r*K)
    np.testing.assert_allclose(score(q),score((1.8*vq)**2/r),atol=1.e-13)
    # For any nonincreasing dark acceleration, replacing it by a constant
    # between the groups raises the outer and lowers the inner force.
    ceiling = envelope(b,np.ones_like(b))[1]
    for host in (("m11b","m11q") if gal==47 else ("m11b",)):
        h = dm[(dm["galaxy"]==gal)&(dm["host"]==host)]
        np.testing.assert_array_equal(h["angle"],a)
        np.testing.assert_allclose(h["kpc"],r)
        for kind in ("sphere","plane52","plane104","plane208","wide104"):
            if kind=="wide104" and host=="m11q":
                continue
            dark = h[kind]
            tot = b+dark
            lo,hi = envelope(b,dark)
            assert lo-1.e-11<=score(tot)<=hi+1.e-11
            if np.all(np.diff(dark)<=0):
                assert hi<=ceiling+1.e-11
            hdr = dict(**key,host=host,kind=kind,offset=np.log10(key["mass"]/h["stellar"][0]))
            trials.append(dict(**hdr,gap_beams=gap,eligible=int(gap>=2),bar=score(b),Q=score(q),
                               halo=score(tot),delta=score(q)-score(tot),low=lo,high=hi,
                               above=score(q)-hi,cap=ceiling,excess=score(q)-ceiling,
                               end_Q=np.log10(q[-1]/q[0]),end_halo=np.log10(tot[-1]/tot[0])))
            for i,angle in enumerate(a):
                profiles.append(dict(**hdr,angle=angle,r=r[i],bar=b[i],Q=q[i],dark=dark[i],
                                     vb=vb[i],vq=vq[i],vh=np.sqrt(tot[i]*r[i]*K)))
assert len(trials)==936
write("trials",trials)
write("profiles",profiles)

def interval(t,k):
    v = [x[k] for x in t]
    return [min(v),max(v)]


report = {}
for gal in (47,133):
    for sample in ("reference","eligible","all"):
        selected = [t for t in trials if t["gal"]==gal]
        if sample!="all":
            selected = [t for t in selected if t["eligible"]]
        if sample=="reference":
            selected = [t for t in selected if t["mesh"]=="fine" and t["kind"]=="plane104"
                        and t["ml"]==(1. if gal==47 else .5) and (gal==133 or t["inc"]==37.4)]
        report[f"{gal}_{sample}"] = dict(n=len(selected), **{
            k:interval(selected,k) for k in ("bar","Q","halo","delta","above","excess","end_Q","end_halo")},
            min_cross_gap=interval(selected,"Q")[0]-interval(selected,"halo")[1])
print(json.dumps(report,indent=2,allow_nan=False))
