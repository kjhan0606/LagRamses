"""Measure the outer acceleration contrast in the actual gas layer of FIRE m11b."""
import csv
import sys
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0,".")
from native import SI, assign, field_at, frame, phantom, poisson, unit, write

def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def win(x):
    k = np.maximum(0.,1.-x*x)
    return k*k*k


def vertical(x,b):
    return -6*x/b**2*np.maximum(0.,1.-(x/b)**2)**2


def aperture(radius,height,b,H,r):
    return win((radius-r)/b)*win(height/H)


def moment(old,b,H,r,neutral):
    rad,z,m,frac,rv = old.T
    weight = aperture(rad,z,b,H,r)
    if neutral:
        weight *= frac
    return (m*weight)@rv


def change(y,x):
    return 100*(y/x-1.)


def field(phi,where):
    return -R*np.einsum("ij,ij->i",er,field_at(phi,dx,where))


def evaluate(label,b,H,tracer,values,level=None):
    bar,total,Q = values
    neutral = tracer=="neutral_proxy"
    mass = m*frac if neutral else m
    def weight(r):
        return mass*aperture(R,z,b,H,r)
    inring = (R>=7.75-b)&(R<=10.25+b)&(abs(z)<H)
    radii,acc = R[inring],bar[inring]
    mu = mass[inring]*win(z[inring]/H)
    def gbar(r):
        a = mu*win((radii-r)/b)
        return (a@acc)/(a@radii)*SI
    ref = gbar(10.25)
    assert ref>0
    def mismatch(r):
        return gbar(r)/ref-1.
    grid = np.linspace(7.75,9.,101)
    y = [mismatch(r) for r in grid]
    roots = [r for r,v in zip(grid,y) if v==0]
    for x0,x1,f0,f1 in zip(grid[:-1],grid[1:],y[:-1],y[1:],strict=True):
        if f0*f1<0:
            roots.append(brentq(mismatch,x0,x1,xtol=1.e-11))
    roots.sort()
    assert all(abs(mismatch(r))<1.e-10 for r in roots)
    info = dict(grid=label,tracer=tracer,b=b,H=H)
    census.append(dict(**info,roots=len(roots),low=min(y),high=max(y),bar_outer=ref))
    cache = {}
    def measure(r):
        if r in cache:
            return cache[r]
        w = weight(r)
        M = w.sum()
        w /= M
        avg = w@R
        g = SI/avg
        c = mass/M
        dr = c*R*vertical(R-r,b)*win(z/H)
        dz = c*R*vertical(z,H)*win((R-r)/b)
        rot = (w@vp)**2
        pressure = (2*w+dr)@p
        steady = w@(vp**2)+(w+dr)@(vr**2)+dz@(vr*vz)+pressure
        now = w@(R*vr)
        T1,T2 = [(now-moment(past[j],b,H,r,neutral)/M)/times[j] for j in (599,598)]
        quad = (times[598]*T1-times[599]*T2)/(times[598]-times[599])
        vals = dict(bar=w@bar*g,total=w@total*g,Q=w@Q*g,rotation=rot*g,
                    steady=steady*g,short=(steady+T1)*g,wide=(steady+T2)*g,quad=(steady+quad)*g)
        assert min(vals[k] for k in ("bar","Q","total"))>0 and np.isfinite(list(vals.values())).all()
        if label in ("256","384","512") and b>=1. and r in (7.75,8.25,9.75):
            t = prior[int(label),tracer,b,H,r]
            for k,x in vals.items():
                np.testing.assert_allclose(x,float(t["g_"+k]),rtol=1.e-10,atol=1.e-24)
        row = dict(**info,r=r,reff=avg,neff=1/(w@w),mass=M,finest="",leaf_neff="",**vals)
        if level is not None:
            width,leaf = level
            row["finest"] = w[width==width.min()].sum()
            leafmass = np.bincount(leaf,weights=w)
            row["leaf_neff"] = 1./(leafmass@leafmass)
        cache[r] = (row,w)
        profiles.append(row)
        return row,w
    targets = [("fixed",7.75,9.75),("fixed",7.75,10.25),("fixed",8.25,10.25)]
    targets += [("equal",r,10.25) for r in roots]
    for kind,lo,hi in targets:
        a,wa = measure(lo)
        c,wc = measure(hi)
        delta = {k:change(c[k],a[k]) for k in laws}
        if kind=="equal":
            assert abs(delta["bar"])<1.e-8
        pairs.append(dict(**info,kind=kind,inner=lo,outer=hi,sep=hi-lo,eff_sep=c["reff"]-a["reff"],
                          overlap=np.minimum(wa,wc).sum(),neff=min(a["neff"],c["neff"]),**delta))


laws = ("bar","total","Q","rotation","steady","short","wide","quad")
with np.load("cells.npz",allow_pickle=False) as src:
    gas,stars,dm = [src[k] for k in ("gas","star","dm")]
with np.load("past.npz",allow_pickle=False) as src:
    past = {j:src["s"+str(j)] for j in (599,598)}
times = {int(t["j"]):float(t["t"]) for t in read("moments")}
assert times[598]<times[599]<times[600]==0.
prior = {(int(t["n"]),t["tracer"],float(t["width"]),float(t["height"]),float(t["r"])):t for t in read("accel")}
normal = frame(gas,10.)
pos = gas[:,:3]
z = pos@normal
plane = pos-z[:,None]*normal
radius = np.linalg.norm(plane,axis=1)
take = (radius>5.)&(radius<13.)&(abs(z)<6.)
R,z,er = radius[take],z[take],unit(plane[take])
v = gas[take,4:7]
vr = np.sum(v*er,axis=1)
vp = np.sum(v*np.cross(normal,er),axis=1)
vz = v@normal
m,frac = gas[take,3],gas[take,7]
p = np.load("energy.npy",allow_pickle=False)[take]*(2./3.)
profiles,census,pairs = [],[],[]


def compare(label,values,level=None):
    for tracer in ("all","neutral_proxy"):
        for b in (.5,1.,1.5,2.):
            for H in (3.,6.):
                evaluate(label,b,H,tracer,values,level)
    print(label,len(census),len(pairs),flush=True)


centres = []
for lev in (8,9):
    with np.load(f"leaf{lev}.npz",allow_pickle=False) as data:
        np.testing.assert_array_equal(data["pos"],pos[take])
        mesh = (data["width"],data["leaf"])
        compare(f"amr{lev}",tuple(data[k] for k in ("bar","total","Q")),mesh)
        centres.append((f"cell{lev}",data["centre"],mesh))

for n,box in ((256,64.),(384,96.),(512,64.)):
    dx = box/n
    where = [(str(n),pos[take],None)]
    if n==512:
        where.extend(centres)
    def sample(phi):
        # Vary only the evaluation point. Project onto the gas element's
        # radial vector and use its own lever arm even at a cell centre.
        return [field(phi,x) for _,x,_ in where]
    bar = poisson(assign([gas,stars],n,dx),dx,.25)
    B = sample(bar)
    L = sample(bar+poisson(assign([dm],n,dx),dx,.25))
    Q = sample(bar+poisson(phantom(bar,dx),dx))
    del bar
    for i,(label,_,lv) in enumerate(where):
        compare(label,(B[i],L[i],Q[i]),lv)
assert len(census)==112 and len(pairs)==3*112+sum(t["roots"] for t in census)
assert np.isfinite([[t[k] for k in laws] for t in pairs]).all()
write("profiles",profiles)
write("pairs",pairs)
write("census",census)
print("M11B_CROSS_VERIFIED")
