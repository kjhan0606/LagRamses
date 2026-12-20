"""Test radial force balance at gas locations with the same projected estimator."""
import csv
import sys

import numpy as np
from scipy.ndimage import gaussian_filter
sys.path.insert(0,".")
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def slope(v):
    assert v.min()>0
    return np.log(v)@trend


def speeds(phi,key):
    # Recover the archived total or QUMOND circular curve independently.
    radius = np.arange(1,161)/8
    points = (radius[:,None,None]*rays).reshape(-1,3)
    field = field_at(phi,dx,points).reshape(len(radius),len(rays),3)
    g = -np.mean((field*rays).sum(axis=2),axis=1)
    np.testing.assert_allclose(g*SI,[float(t[key]) for t in ref],rtol=1.e-9,atol=1.e-24)
    assert g.min()>0
    speed = np.interp(R,np.r_[0.,radius],np.r_[0.,np.sqrt(g*radius)])
    # Return local squared speeds with their signs intact. Only inward
    # accelerations admit this purely kinematic speed proxy.
    def local(at):
        return -R*np.einsum("ij,ij->i",field_at(phi,dx,at),radial)
    return speed,local(plane),local(p)


def collect(a,beam,all_v,ok):
    X = np.cos(np.radians(a))*e1+np.sin(np.radians(a))*e2
    Y = np.cross(axis,X)
    los = s*Y+c*axis
    i,j = [np.floor(z/.1+220).astype(int) for z in (p@X,p@(c*Y-s*axis))]
    assert min(i.min(),j.min())>=0 and max(i.max(),j.max())<440
    ix = i*440+j
    k1,k2 = kernel[beam]
    den = k2[:,ix]@w
    loss = k2[:,ix]@(w*(~ok))/den
    # A separate bound on the fraction of the absolute numerator kernel.
    lost_weight = abs(k1[:,ix])@(w*(~ok))/(abs(k1[:,ix])@w)
    tag = dict(host=h,n=n,angle=a,beam=beam)
    gas_v = v@los
    factor = s*(p@X)/R
    az = np.einsum("ij,ij->i",v,np.cross(axis,radial))
    for masked in (False,True):
        keep = ok if masked else np.ones_like(ok)
        weight = w[keep]
        idx = ix[keep]
        fit = (k1[:,idx]*weight)/(k2[:,idx]@weight)[:,None]
        curves = {"gas":fit@gas_v[keep],"az":fit@(az[keep]*factor[keep])}
        for law,(mean,mid,cell) in all_v.items():
            curves[law] = fit@(mean[keep]*factor[keep])
            if masked:
                curves[law+"_plane"] = fit@(np.sqrt(mid[keep])*factor[keep])
                curves[law+"_cell"] = fit@(np.sqrt(cell[keep])*factor[keep])
        if not masked:
            old = projected[h,a,beam]
            for k in ("gas","total","Q"):
                if n==512 or k=="gas":
                    np.testing.assert_allclose(curves[k],[float(t[k]) for t in old],rtol=0.,atol=1.e-7)
            full = curves
            continue
        for j,r in enumerate(radii):
            rings.append(dict(**tag,r=r,lost_den=loss[j],lost_kernel=lost_weight[j],
                              **{"full_"+k:y[j] for k,y in full.items()},**{k:y[j] for k,y in curves.items()}))
        slopes.append(dict(**tag,lost_den=loss.max(),lost_kernel=lost_weight.max(),
                           **{"full_"+k:slope(y) for k,y in full.items()},**{k:slope(y) for k,y in curves.items()}))
        for k,y in curves.items():
            residual = y-curves["gas"]
            errors.append(dict(**tag,field=k,bias=np.mean(residual),rms=np.sqrt(np.mean(residual**2)),
                               delta=slope(y)-slope(curves["gas"])))


check()
radii = np.arange(7.25,10.,.5)
x = np.log(radii)
x -= x.mean()
trend = x/(x@x)
s,c = np.sin(np.pi/3),np.cos(np.pi/3)
u = (np.arange(440)-219.5)*.1
r = np.hypot(u[:,None],u[None,:]/c)
f = s*u[:,None]/r
sel = np.floor(2*radii)[:,None,None]==np.floor(2*r)
kernel = {b:gaussian_filter(np.stack([sel*f,sel*f*f]),(0.,0.)+(b/.2354820045,)*2,
                            mode="constant",truncate=4.).reshape(2,6,-1) for b in (1,2)}
projected = {}
for t in read("rotation"):
    projected.setdefault((t["host"],int(t["angle"]),int(t["beam"])),[]).append(t)
rings,slopes,errors = [],[],[]
for h,views in (("m11h",[90,270]),("m11c",[45,225]),("m11b",range(0,360,45))):
    with np.load(h+".npz",allow_pickle=False) as data:
        gas,star,dm = [data[k] for k in ("gas","star","dm")]
    axis = frame(gas,10.)
    e1 = unit(np.cross(axis,np.eye(3)[np.argmin(abs(axis))]))
    e2 = np.cross(axis,e1)
    theta = np.arange(256)*np.pi/128
    rays = np.cos(theta[:,None])*e1+np.sin(theta[:,None])*e2
    p,v,w = gas[:,:3],gas[:,4:7],gas[:,3]*gas[:,7]
    plane = p-(p@axis)[:,None]*axis
    R = np.linalg.norm(plane,axis=1)
    assert R.min()>0 and R.max()<=20.
    radial = plane/R[:,None]
    for n,box in ((256,64.),(384,96.),(512,64.)):
        dx = box/n
        ref = [t for t in read("m11c" if h=="m11c" else "core") if t.get("halo",h)==h and int(t["n"])==n]
        ref.sort(key=lambda t:float(t.get("R",t.get("radius"))))
        np.testing.assert_array_equal([float(t.get("R",t.get("radius"))) for t in ref],np.arange(1,161)/8)
        bar = poisson(assign([gas,star],n,dx),dx,.25)
        laws = {"Q":speeds(bar+poisson(phantom(bar,dx),dx),"Q"),
                "total":speeds(bar+poisson(assign([dm],n,dx),dx,.25),"total")}
        del bar
        valid = np.ones(len(R),dtype=bool)
        for field in laws.values():
            assert np.isfinite(field).all()
            valid &= (field[1]>0)&(field[2]>0)
        for a in views:
            for b in (1,2):
                collect(a,b,laws,valid)
        print(h,n,"outward cells",sum(~valid),flush=True)
assert len(slopes)==72 and len(rings)==432
write("local",rings)
write("slopes",slopes)
write("errors",errors)
print("FIRE_LOCAL_FORCE_VERIFIED")
