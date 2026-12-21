"""Eliminate a dark force normalization from two stellar momentum equations."""
import csv
import sys
import numpy as np
sys.path.insert(0, ".")
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write
from window import read, taper


def audit():
    phase = np.arange(32768)*2*np.pi/32768
    x = np.array([6*np.cos(phase),4.3*np.sin(phase),1.3*np.cos(2*phase+.3)]).T
    v = np.array([-6*np.sin(phase),4.3*np.cos(phase),-2.6*np.sin(2*phase+.3)]).T
    a = -x*np.array([1.,1.,4.])
    r = np.linalg.norm(x[:,:2],axis=1)
    vr = np.sum(x[:,:2]*v[:,:2],axis=1)/r
    u,du = taper((r-5.65)/1.5)
    w,dw = taper(x[:,2]/2)
    B = u*w
    deriv = du*w*vr/1.5+u*dw*v[:,2]/2
    centered = x-np.average(x,axis=0,weights=B)
    lhs = np.sum(v*(B[:,None]*v+deriv[:,None]*centered),axis=0)
    rhs = -np.sum(B[:,None]*centered*(a+[2.,3.,-1.]),axis=0)
    np.testing.assert_allclose(lhs,rhs,rtol=1.e-10)
    print("Cartesian orbit verified",flush=True)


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



basis = np.column_stack([e1,np.cross(axis,e1),axis])
np.testing.assert_allclose(basis.T@basis,np.eye(3),atol=1.e-14)
points = x@basis
velocities = {k:(v-w)@basis for k,w in (("raw",0.),("stellar",bulk))}


def measure(phi,dx):
    mid = -(field_at(phi,dx,rings).reshape(len(nodes),256,3)*rays).sum(axis=2).mean(axis=1)
    return mid, field_at(phi,dx,x)@basis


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
    print(n,"fields checked",flush=True)
    return np.array([ab, ad, ap])


grids = ((256,64.),(384,96.),(512,64.))
fields = [evaluate(*pair) for pair in grids]
rows, full = [], []
old = read("moments")
assert len(old)==39
for ref in old:
    r0,h = float(ref["r"]),float(ref["h"])
    w = (abs(R-r0)<1.5)&(abs(z)<h)
    a,da = taper((R[w]-r0)/1.5)
    u,du = taper(z[w]/h)
    B = a*u
    weights = m[w]/(m[w]@B)
    p = points[w]
    C = (weights*B)@p
    F = (p-C)*B[:,None]
    np.testing.assert_allclose(weights@F,0.,atol=1.e-12)
    grad = np.column_stack([(da*u/(1.5*R[w]))[:,None]*p[:,:2], a*du/h])
    result = dict(host=name,r=r0,h=h,prior=int(ref["eligible"]))
    for mode,vel3 in velocities.items():
        vel3 = vel3[w]
        adv = (vel3*grad).sum(axis=1)
        kinetic = weights@(vel3*(B[:,None]*vel3+(p-C)*adv[:,None]))
        result[mode+"_r"] = kinetic[0]+kinetic[1]
        result[mode+"_z"] = kinetic[2]
        np.testing.assert_allclose(kinetic[2],float(ref[mode]),rtol=1.e-10,atol=1.e-9)
    totals, signals = [], []
    positive = True
    for (n,L),field in zip(grids,fields):
        J = -np.einsum("i,ik,jik->jk",weights,F,field[:,w,:])
        br,dr,pr = J[:,0]+J[:,1]
        bz,dz,pz = J[:,2]
        assert dr!=0
        alpha = dz/dr
        scale = pr/dr
        matched = bz+scale*dz
        native = bz+dz
        q = bz+pz
        tag = {256:"_base",384:"_wide",512:""}[n]
        np.testing.assert_allclose([native,q],[float(ref[key+tag]) for key in ("native","Q")],
                                   rtol=1.e-9,atol=1.e-8)
        totals.append([br+dr,br+pr,native,q,matched])
        positive &= min(dr,pr,*totals[-1])>0
        signal = pz-alpha*pr
        signals.append(signal)
        np.testing.assert_allclose(signal,q-matched,rtol=1.e-10,atol=1.e-10)
        for t in (.2,1.,3.):
            np.testing.assert_allclose((bz+t*dz)-bz-alpha*((br+t*dr)-br),0.,atol=1.e-9)
        full.append(dict(**result,n=n,br=br,dr=dr,pr=pr,bz=bz,dz=dz,pz=pz,alpha=alpha,scale=scale,
                         native=native,Q=q,matched=matched,signal=signal))
    grid = np.array(totals)
    err = np.max(abs(grid[1:]/grid[0]-1)) if positive else None
    ok = int(result["prior"] and positive and err<.05)
    out = dict(**full[-1],positive=int(positive),err=err,eligible=ok,
               stable=int(min(signals)>0 or max(signals)<0),
               fixed_error=result["raw_z"]-native)
    for mode in velocities:
        fitted = (result[mode+"_r"]-br)/dr
        out[mode+"_scale"] = fitted
        out[mode+"_error"] = result[mode+"_z"]-bz-fitted*dz
    rows.append(out)
assert len(full)==117 and len(rows)==39
write("joint",rows)
write("grids",full)
print("JOINT_STELLAR_VERIFIED")
