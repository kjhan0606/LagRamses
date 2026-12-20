"""Weak radial momentum budget in a FIRE-2 aperture, with compact spatial weights."""
import csv
import sys

import numpy as np
sys.path.insert(0,".")
from native import SI, assign, field_at, frame, poisson, unit, write


def window(x,b):
    k = np.maximum(1.-(x/b)**2,0.)
    return k**3,-6*x*k**2/b**2


def terms(m,R,z,vr,vp,vz,thermal,g,r,b,H):
    # Multiply the radially projected conservative momentum equation
    # by R W(R,z), integrate by parts, then divide by integral rho W.
    F,dF = window(R-r,b)
    Z,dZ = window(z,H)
    mass = m@(F*Z)
    w = (m/mass)*(F*Z)
    wr,wz = (m/mass)*(R*dF*Z),(m/mass)*(R*F*dZ)
    assert abs(w.sum()-1)<1.e-12
    mean = w@vp
    cr = (w+wr)@(vr**2)
    cz = wz@(vr*vz)
    cp = w@((vp-mean)**2)
    p = (2*w+wr)@thermal
    target = w@g
    residual = target-(mean**2+cp+cr+cz+p)
    np.testing.assert_allclose(residual,w@(g-vp**2-vr**2-2*thermal)-wr@(vr**2+thermal)-cz,
                               rtol=1.e-10,atol=1.e-8)
    return dict(neff=1./(w@w),mass=mass,vphi=mean,vr=w@vr,force=target,
                deficit=target-mean**2,az_variance=cp,radial=cr,vertical_flux=cz,
                pressure=p,unclosed=residual)


# A smooth field with a known force identity. The cylindrical volume
# contributes a factor R. Test all signs including the vertical boundary term.
u,q = np.polynomial.legendre.leggauss(64)
r0,b,H = 8.,1.5,5.
r,z = [x.ravel() for x in np.meshgrid(r0+b*u,H*u)]
m = np.outer(q,q).ravel()*r
vr,vz,vp = 2*r,-3*z,80.+r
thermal = 90.-4*r
# -d(R vr^2)/dR = -12 R^2, -R d(vr vz)/dz = +6 R^2
exact = vp**2-12*r**2+6*r**2+4*r
trial = terms(m,r,z,vr,vp,vz,thermal,exact,r0,b,H)
assert abs(trial["unclosed"])<1.e-8 and trial["pressure"]>0 and trial["vertical_flux"]>0
print("analytic residual",trial["unclosed"],flush=True)

with np.load("m11h_native.npz",allow_pickle=False) as data:
    gas,star,dm = [data[k] for k in ("gas","star","dm")]
energy = np.load("energy.npy",allow_pickle=False)
assert energy.shape==(len(gas),) and energy.min()>0
axis = frame(gas,10.)
pos = gas[:,:3]
height = pos@axis
plane = pos-height[:,None]*axis
radius = np.linalg.norm(plane,axis=1)
# The largest window is wholly within the 20 kpc input sphere.
keep = (radius>5.)&(radius<12.)&(abs(height)<10.)
R,z = radius[keep],height[keep]
er = unit(plane[keep])
v = gas[keep,4:7]
vr = np.einsum("ij,ij->i",v,er)
vp = np.einsum("ij,ij->i",v,np.cross(axis,er))
vz = v@axis
thermal = energy[keep]*(2./3.)
m = gas[keep,3]
with open("core.csv") as f:
    ref = [t for t in csv.DictReader(f) if t["halo"]=="m11h"]
e1 = unit(np.cross(axis,np.eye(3)[np.argmin(abs(axis))]))
e2 = np.cross(axis,e1)
theta = np.arange(256)*np.pi/128
rays = np.cos(theta[:,None])*e1+np.sin(theta[:,None])*e2
nodes = np.arange(1,161)/8
points = (nodes[:,None,None]*rays).reshape(-1,3)
rows = []
for n,box in ((256,64.),(384,96.),(512,64.)):
    dx = box/n
    phi = poisson(assign([gas,star,dm],n,dx),dx,.25)
    field = field_at(phi,dx,points).reshape(len(nodes),len(rays),3)
    inward = -np.mean((field*rays).sum(axis=2),axis=1)
    cf = sorted([t for t in ref if int(t["n"])==n],key=lambda t:float(t["radius"]))
    np.testing.assert_allclose(inward*SI,[float(t["total"]) for t in cf],rtol=1.e-8,atol=1.e-24)
    g = -R*np.einsum("ij,ij->i",er,field_at(phi,dx,pos[keep]))
    del phi
    for tracer,weight in (("all",m),("neutral_proxy",m*gas[keep,7])):
        for width in (1.,1.5,2.):
            for height in (3.,6.,10.):
                for r in np.arange(7.25,10.,.5):
                    assert np.hypot(r+width,height)<20. and r-width>5. and r+width<12.
                    t = terms(weight,R,z,vr,vp,vz,thermal,g,r,width,height)
                    assert t["force"]>0 and t["neff"]>=100
                    rows.append(dict(n=n,box=box,tracer=tracer,width=width,height=height,r=r,**t))
    print(n,flush=True)
assert len(rows)==324
write("budget",rows)
print("FIRE_RADIAL_BUDGET_VERIFIED")
