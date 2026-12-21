"""Compact vertical Jeans moments on native FIRE-2 stars in three periodic fields."""
import csv
import sys
import numpy as np

sys.path.insert(0, ".")
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write


def read(path):
    with open(path+".csv") as f:
        return list(csv.DictReader(f))


def taper(x):
    u = np.maximum(0., 1.-x*x)
    return u**3, -6*x*u*u


def window(r, z, r0, h, center):
    a, da = taper((r-r0)/1.5)
    b, db = taper(z/h)
    B = a*b
    return B, B*(z-center), da*b*(z-center)/1.5, B+a*db*(z-center)/h


def audit():
    # Check analytic differentiation along an orbit in a harmonic potential.
    u = np.arange(8192)*2*np.pi/8192
    r, z = 5.+1.12*np.cos(u), 1.55*np.sin(2*u+.3)
    vr, vz, az = -1.12*np.sin(u), 3.1*np.cos(2*u+.3), -4*z
    B, F, Fr, Fz = window(r,z,5.45,2.,.2)
    kin = vz*(vr*Fr+vz*Fz)
    np.testing.assert_allclose(kin.mean(), -(F*az).mean(), rtol=1.e-9)
    assert abs((vr*Fr*vz).mean()) > .001
    eps = 1.e-6
    fp, fm = [window(r+t*vr,z+t*vz,5.45,2.,.2)[1] for t in (eps,-eps)]
    np.testing.assert_allclose((fp-fm)/(2*eps),vr*Fr+vz*Fz,atol=2.e-8)
    print("periodic orbit and derivative verified",flush=True)


check()
audit()
name = sys.argv[1]
prior = [x for x in read("archive") if x["host"]==name and x["sign"]=="0"]
windows = {float(x["r"]):int(x["eligible"]) for x in read("windows") if x["host"]==name}
np.testing.assert_array_equal(sorted(windows), np.arange(6,119)/8)
assert len(prior)==480
with np.load("particles.npz", allow_pickle=False) as data:
    axis = frame(data["gas"], 10.)
    gas, stars, dm = [data[t].astype(float) for t in ("gas","star","dm")]
assert stars.shape[1]>=7 and np.isfinite(stars).all()
e1 = unit(np.cross(axis, np.eye(3)[np.argmin(abs(axis))]))
theta = np.arange(256)*(2*np.pi/256)
rays = np.cos(theta[:,None])*e1+np.sin(theta[:,None])*np.cross(axis,e1)
nodes = np.arange(1,161)/8
rings = (nodes[:,None,None]*rays).reshape(-1,3)
radius = np.linalg.norm(stars[:,:3],axis=1)
inner = radius<8.
bulk = np.average(stars[inner,4:7],weights=stars[inner,3],axis=0)
height = stars[:,:3]@axis
rad = np.linalg.norm(stars[:,:3]-height[:,None]*axis,axis=1)
use = (rad>2.75)&(rad<11.75)&(abs(height)<4.)
x, m, v = stars[use,:3],stars[use,3],stars[use,4:7]
R,z,s = rad[use],height[use],radius[use]
radial = (x-z[:,None]*axis)/R[:,None]
vel = {k:(((v-w)*radial).sum(axis=1),(v-w)@axis) for k,w in (("raw",0.),("stellar",bulk))}
assert len(s)>0 and s.min()>nodes.min() and s.max()<nodes.max()


def measure(phi,dx):
    mid = -(field_at(phi,dx,rings).reshape(len(nodes),256,3)*rays).sum(axis=2).mean(axis=1)
    return mid, field_at(phi,dx,x)@axis


def evaluate(n,L):
    dx = L/n
    dark, ad = measure(poisson(assign([dm],n,dx),dx,.25),dx)
    phi = poisson(assign([gas,stars],n,dx),dx,.25)
    b, ab = measure(phi,dx)
    p, ap = measure(poisson(phantom(phi,dx),dx),dx)
    ref = [row for row in prior if int(row["n"])==n]
    np.testing.assert_array_equal(nodes,[float(row["r"]) for row in ref])
    for key,arr in (("bar",b),("total",b+dark),("Q",b+p)):
        np.testing.assert_allclose(arr*SI,[float(row[key]) for row in ref],rtol=1.e-8,atol=1.e-23)
    pp, dd = [np.interp(s,nodes,t) for t in (p,dark)]
    assert np.all(dd!=0)
    accelerations = dict(native=ab+ad,Q=ab+ap,matched=ab+ad*pp/dd,sphere=ab-pp*z/s)
    print(n, "midplane verified",flush=True)
    return accelerations,(pp>0)&(dd>0)


fields = [evaluate(n,L) for n,L in ((256,64.),(384,96.),(512,64.))]
rows = []
for r0 in np.arange(4.25,10.5,.5):
    for h in (2.,3.,4.):
        w = (abs(R-r0)<1.5)&(abs(z)<h)
        assert w.any()
        a,u = R[w], z[w]
        B = window(a,u,r0,h,0.)[0]
        mass = m[w]*B
        center = np.average(u,weights=mass)
        B,F,Fr,Fz = window(a,u,r0,h,center)
        weights = m[w]/mass.sum()
        neff = mass.sum()**2/(mass@mass)
        assert abs(weights@F)<1.e-12
        row = dict(host=name,r=r0,h=h,n=len(u),neff=neff,center=center,radial=windows[r0],
                   bulk_z=bulk@axis)
        for label,(vr,vz) in vel.items():
            row[label+"_vertical"] = weights@(vz[w]**2*Fz)
            row[label+"_radial"] = weights@(vz[w]*vr[w]*Fr)
            row[label] = row[label+"_vertical"]+row[label+"_radial"]
        positive = all(valid[w].all() for _,valid in fields)
        err = []
        for k in ("native","Q","matched","sphere"):
            values = [-weights@(F*acc[k][w]) for acc,_ in fields]
            base,wide,fine = values
            row[k],row[k+"_base"],row[k+"_wide"] = fine,base,wide
            positive &= min(values)>0
            if base!=0:
                err.extend([abs(fine/base-1),abs(wide/base-1)])
        row["positive"] = int(positive)
        row["error"] = max(err,default=None)
        row["eligible"] = int(windows[r0] and neff>=100 and positive and max(err)<.05)
        # Conditional sampling sensitivity of T-J to independent stellar weights
        # at fixed forces, including the shift of the weighted height Z.
        vr,vz = [t[w] for t in vel["raw"]]
        az = fields[-1][0]["native"][w]
        term = vz*(vr*Fr+vz*Fz)+az*F
        residual = row["raw"]-row["native"]
        np.testing.assert_allclose(weights@term,residual,atol=1.e-9)
        _,F1,Fr1,Fz1 = window(a,u,r0,h,center+1.)
        slope = weights@(vz*(vr*(Fr1-Fr)+vz*(Fz1-Fz))+az*(F1-F))
        effect = weights*(term-B*residual+slope*F)
        assert abs(effect.sum())<1.e-8
        row["conditional_rms"] = np.linalg.norm(effect)
        rows.append(row)
assert len(rows)==39
write("moments",rows)
print("STELLAR_VERTICAL_VERIFIED")
