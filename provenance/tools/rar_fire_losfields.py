"""Stellar kinetic and gravitational tensors, including the unaveraged native forces."""
import sys
import numpy as np

sys.path.insert(0,".")
from native import SI, assign, check, phantom, field_at, frame, poisson, unit, write
from window import read, taper

names = ("m11b","m11c","m11d","m11e","m11h","m11i","m11q","m11v")
donor = sys.argv[1]
assert donor in names
grids = ((256,64.), (384,96.), (512,64.))
radii = np.arange(4.25,10.5,.5)
heights = (2.,3.,4.)
nr,nz = 161,161


def axes(gas):
    normal = frame(gas,10.)
    e = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
    return np.column_stack([e,np.cross(normal,e),normal])


def tabulate(phi, dx, basis):
    # Use the same points for all four quadrature variants.
    t = np.arange(64)*2*np.pi/64
    rays = np.column_stack([np.cos(t),np.sin(t),np.zeros(len(t))])@basis.T
    R = np.arange(nr)/8
    Z = np.arange(nz)/8
    table = np.zeros((2,2,nr,nz))
    for i in range(0,nr,8):
        r = R[i:i+8]
        for side in (-1,1):
            xyz = r[:,None,None,None]*rays+side*Z[None,:,None,None]*basis[:,2]
            vec = field_at(phi,dx,xyz.reshape(-1,3)).reshape(xyz.shape)
            acc = np.stack([(vec*rays).sum(axis=3),side*(vec@basis[:,2])])
            for q in (0,1):
                table[q,:,i:i+len(r)] += .5*acc[:,:,:,q::2].mean(axis=3)
    np.testing.assert_allclose(table[:,1,:,0],0.,atol=1.e-10)
    return table


def sample(table, r, z, stride):
    # Bilinear interpolation at each stellar position.
    x,y = r*8/stride, abs(z)*8/stride
    i,j = x.astype(int),y.astype(int)
    a,b = x-i,y-j
    t = table[:,::stride,::stride]
    f = ((1-a)*((1-b)*t[:,i,j]+b*t[:,i,j+1])
         +a*((1-b)*t[:,i+1,j]+b*t[:,i+1,j+1]))
    f[1] *= np.sign(z)
    return f



def tracer(name):
    with np.load(name+".npz",allow_pickle=False) as f:
        basis = axes(f["gas"])
        st = f["star"].astype(float)
    p = st[:,:3]@basis
    v = st[:,4:7]@basis
    return basis,st[:,:3],p,v,st[:,3]


def record(name, n, key, p, mass, field):
    radial = np.linalg.norm(p,axis=1)
    assert radial.max()<=20.
    for aperture in (10,15,20):
        sel = radial<=aperture
        w = mass[sel]/mass[sel].sum()
        a = p[sel] if key!="kinetic" else field[sel]
        a = a-w@a
        b = -field[sel] if key!="kinetic" else a
        mat = (a.T*w)@b
        for u in (unit(np.array([.4,.7,-.3])),unit(np.array([1.,0.,1.]))):
            np.testing.assert_allclose(u@mat@u,(a@u*w)@(b@u),rtol=1.e-10,atol=1.e-9)
        row = dict(host=name,donor=donor,n=n,kind=key,aperture=aperture,mass=mass[sel].sum(),count=sum(sel))
        for i in range(3):
            for j in range(3):
                row[f"a{i}{j}"] = mat[i,j]
        rows.append(row)


def transfer(n,tab):
    for name in targets:
        _,_,p,v,m = tracer(name)
        r = np.hypot(p[:,0],p[:,1])
        z = p[:,2]
        assert min(r)>0 and max(r)<20. and max(abs(z))<20.
        for key,T in (("transfer",tab.mean(axis=0)),("half",tab[0])):
            fr,fz = sample(T,r,z,1)
            acc = np.column_stack([fr[:,None]*p[:,:2]/r[:,None], fz])
            record(name,n,key,p,m,acc)


check()
targets = ("m11b","m11c","m11h")
rows = []
with np.load(donor+".npz",allow_pickle=False) as f:
    basis = axes(f["gas"])
    dm = f["dm"]
    if donor in targets:
        gas,stars = f["gas"],f["star"]
ref = [t for t in read("archive") if int(t["sign"])==0 and t["host"]==donor]
nodes = np.arange(1,161)/8
t = np.arange(256)*2*np.pi/256
rays = np.column_stack([np.cos(t),np.sin(t),np.zeros(len(t))])@basis.T
pts = (nodes[:,None,None]*rays).reshape(-1,3)
if donor in targets:
    _,xyz,p,v,m = tracer(donor)
    record(donor,0,"kinetic",p,m,v)
for n,L in grids:
    dx = L/n
    expected = [r for r in ref if int(r["n"])==n]
    np.testing.assert_array_equal(nodes,[float(r["r"]) for r in expected])
    def verify(phi,key):
        curve = -(field_at(phi,dx,pts).reshape(len(nodes),256,3)*rays).sum(axis=2).mean(axis=1)*SI
        y = np.array([float(r[key]) for r in expected])
        if key!="bar":
            y -= np.array([float(r["bar"]) for r in expected])
        np.testing.assert_allclose(curve,y,rtol=1.e-8,atol=1.e-22)
        if donor in targets:
            record(donor,n,key,p,m,field_at(phi,dx,xyz)@basis)
    dark = poisson(assign([dm],n,dx),dx,.25)
    verify(dark,"total")
    tab = tabulate(dark,dx,basis)
    del dark
    transfer(n,tab)
    if donor in targets:
        phi = poisson(assign([gas,stars],n,dx),dx,.25)
        verify(phi,"bar")
        verify(poisson(phantom(phi,dx),dx),"Q")
        del phi
    print(n,"verified",flush=True)
assert len(rows)==54+30*(donor in targets)
write("tensors",rows)
print("LOS_FIELDS_VERIFIED")
