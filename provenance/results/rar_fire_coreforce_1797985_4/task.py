"""Integrate three independent forces on the identical gas cells and windows."""
import csv
import sys

import numpy as np
sys.path.insert(0,".")
from native import SI, assign, field_at, frame, phantom, poisson, unit, write


def sample(phi,law):
    mid = field_at(phi,dx,points).reshape(len(nodes),len(rays),3)
    check = -SI*np.mean((mid*rays).sum(axis=2),axis=1)
    np.testing.assert_allclose(check,[float(t[law]) for t in refs],rtol=1.e-9,atol=1.e-24)
    vals = -R*np.einsum("ij,ij->i",er,field_at(phi,dx,pos[keep]))
    assert np.isfinite(vals).all()
    return vals


def win(x):
    return np.maximum(1.-x*x,0.)**3


label = sys.argv[1]
with np.load("cells.npz",allow_pickle=False) as data:
    gas,star,dm = [data[k] for k in ("gas","star","dm")]
normal = frame(gas,10.)
pos = gas[:,:3]
z = pos@normal
plane = pos-z[:,None]*normal
radius = np.linalg.norm(plane,axis=1)
keep = (radius>5.)&(radius<12.)&(abs(z)<10.)
R,z = radius[keep],z[keep]
er = unit(plane[keep])
e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal,e1)
theta = np.arange(256)*np.pi/128
rays = np.cos(theta[:,None])*e1+np.sin(theta[:,None])*e2
nodes = np.arange(1,161)/8
points = (nodes[:,None,None]*rays).reshape(-1,3)
with open("profile.csv") as f:
    archive = [t for t in csv.DictReader(f) if t.get("halo",label)==label]
if label=="m11h":
    with open("pilot.csv") as f:
        pilot = {(int(t["n"]),t["tracer"],float(t["width"]),float(t["height"]),float(t["r"])):t
                 for t in csv.DictReader(f)}
rows = []
for n,box in ((256,64.),(384,96.),(512,64.)):
    dx = box/n
    refs = [t for t in archive if int(t["n"])==n]
    refs.sort(key=lambda t:float(t.get("R",t.get("radius"))))
    np.testing.assert_array_equal(nodes,[float(t.get("R",t.get("radius"))) for t in refs])
    bar = poisson(assign([gas,star],n,dx),dx,.25)
    B = sample(bar,"bar")
    Q = sample(bar+poisson(phantom(bar,dx),dx),"Q")
    L = sample(bar+poisson(assign([dm],n,dx),dx,.25),"total")
    del bar
    m = gas[keep,3]
    for tracer,weight in (("all",m),("neutral_proxy",m*gas[keep,7])):
        for b in (1.,1.5,2.):
            for H in (3.,6.,10.):
                for r in np.arange(7.25,10.,.5):
                    wt = weight*win((R-r)/b)*win(z/H)
                    mass = wt.sum()
                    assert mass>0
                    w = wt/mass
                    row = dict(host=label,n=n,box=box,tracer=tracer,width=b,height=H,r=r,
                               mass=mass,neff=1./(w@w),reff=w@R,bar=w@B,total=w@L,Q=w@Q)
                    # Outward accelerations enter with their sign.
                    for k,g in (("bar",B),("total",L),("Q",Q)):
                        row["out_"+k] = w[g<0].sum()
                        row["g_"+k] = row[k]*SI/row["reff"]
                    if label=="m11h":
                        old = pilot[n,tracer,b,H,r]
                        np.testing.assert_allclose([mass,row["neff"],row["total"]],
                            [float(old[k]) for k in ("mass","neff","force")],rtol=1.e-10,atol=1.e-9)
                    rows.append(row)
    print(label,n,len(rows),flush=True)
assert len(rows)==324
write("fields",rows)
print("FIRE_CORE_FORCES_VERIFIED")
