"""Spherical averages of the simulated Newtonian and static QUMOND fields."""
import csv
import sys
import numpy as np

sys.path.insert(0,".")
from native import SI, G, A0, assign, check, phantom, field_at, frame, poisson, unit, write


def table(path):
    with open(path+".csv") as f:
        return list(csv.DictReader(f))


def sphere(n):
    mu,w = np.polynomial.legendre.leggauss(n)
    phi = (np.arange(2*n)+.5)*np.pi/n
    r = np.sqrt(1-mu[:,None]**2)
    rays = np.stack(np.broadcast_arrays(r*np.cos(phi),r*np.sin(phi),mu[:,None]),axis=2)
    weights = np.repeat(w/(4*n),2*n)
    rays = rays.reshape(-1,3)
    np.testing.assert_allclose((rays.T*weights)@rays,np.eye(3)/3,atol=2.e-13)
    np.testing.assert_allclose(weights@rays,0.,atol=2.e-13)
    return rays,weights


check()
host = sys.argv[1]
with np.load(host+".npz",allow_pickle=False) as z:
    gas,star,dm = [z[k] for k in ("gas","star","dm")]
shells = (12,16,18)
masses = {float(t["r"]):float(t["dm"]) for t in table("mass") if t["h"]==host}
enclosed = {}
for key,parts in (("bar",[gas,star]),("dm",[dm])):
    m = np.zeros(len(shells)+1)
    for p in parts:
        ix = np.searchsorted(shells,np.linalg.norm(p[:,:3],axis=1))
        m += [p[ix==i,3].sum() for i in range(len(m))]
    enclosed[key] = m.cumsum()
    if key=="dm":
        np.testing.assert_allclose(enclosed[key][:-1],[masses[r] for r in shells],rtol=1.e-10)
normal = frame(gas,10.)
e = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
t = np.arange(256)*2*np.pi/256
rays = np.cos(t[:,None])*e+np.sin(t[:,None])*np.cross(normal,e)
nodes = np.arange(1,161)/8
pts = (nodes[:,None,None]*rays).reshape(-1,3)
ref = [t for t in table("archive") if int(t["sign"])==0 and t["host"]==host]
quadrature = {k:sphere(k) for k in (96,192)}
rows = []
for n,L in ((256,64.),(384,96.),(512,64.)):
    dx = L/n
    expected = [r for r in ref if int(r["n"])==n]
    np.testing.assert_array_equal(nodes,[float(r["r"]) for r in expected])
    stats = {(r,k):dict(host=host,n=n,length=L,r=r,order=k) for r in shells for k in quadrature}

    def measure(phi,key,column):
        a = field_at(phi,dx,pts).reshape(len(nodes),256,3)
        curve = -(a*rays).sum(axis=2).mean(axis=1)*SI
        y = np.array([float(v[column]) for v in expected])
        if key!="bar":
            y -= np.array([float(v["bar"]) for v in expected])
        np.testing.assert_allclose(curve,y,rtol=1.e-8,atol=1.e-22)
        for (r,k),row in stats.items():
            u,w = quadrature[k]
            field = field_at(phi,dx,r*u)
            inward = -np.einsum("ij,ij->i",field,u)
            row[key] = g = w@inward
            assert np.isfinite(g) and g>0
            if key=="bar":
                mag = np.linalg.norm(field,axis=1)
                row["flux"] = w@(inward*.5*(np.sqrt(1+4*A0/mag)-1))
            if key=="extra":
                row["flux_error"] = g/row["flux"]-1
                assert abs(row["flux_error"])<.005
            else:
                m = enclosed[key]
                point = G*(m[shells.index(r)]-4*np.pi/3*(r/L)**3*m[-1])/r**2
                row[key+"_point"] = point
                row[key+"_error"] = g/point-1
                # Particle census does not include the smoothing of the field.
                assert abs(row[key+"_error"])<.05

    measure(poisson(assign([dm],n,dx),dx,.25),"dm","total")
    phi = poisson(assign([gas,star],n,dx),dx,.25)
    measure(phi,"bar","bar")
    measure(poisson(phantom(phi,dx),dx),"extra","Q")
    del phi
    for r in shells:
        for key in ("bar","dm","extra"):
            assert abs(stats[r,96][key]/stats[r,192][key]-1)<.002
    rows.extend(stats.values())
    print(host,n,"verified",flush=True)
write("shells",rows)
print("SPHERICAL_FIELDS_VERIFIED")
