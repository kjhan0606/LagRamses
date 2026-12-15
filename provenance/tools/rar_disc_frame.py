"""Disc frame and signed in-plane halo angle in centred, unwrapped coordinates."""
import numpy as np
from ddo133_particles import estimate


def unit(v):
    norm = np.linalg.norm(v)
    if not np.isfinite(norm) or norm<=1.e-12:
        raise ValueError('Undefined direction')
    return v/norm


def frame(x,v,m,reference):
    """Preselected rotating tracer. v may include a common bulk velocity."""
    x,v,m = (np.asarray(a,float) for a in (x,v,m))
    if (x.shape!=(len(m),3) or v.shape!=x.shape or m.shape!=(len(x),)
            or not np.isfinite(m).all() or not np.all(m>0) or not len(x)):
        raise ValueError('Invalid tracer')
    momentum = np.cross(x,v-np.average(v,weights=m,axis=0))*m[:,None]
    scale = np.linalg.norm(momentum,axis=1).sum()
    if not scale>0:
        raise ValueError('No rotation')
    spin = momentum.sum(0)/scale
    z = unit(spin)
    ref = unit(np.asarray(reference,float))
    a = unit(ref-(ref@z)*z)
    rotation = np.stack([a,np.cross(z,a),z])
    np.testing.assert_allclose(rotation@rotation.T,np.eye(3),atol=1.e-10)
    return rotation,np.linalg.norm(spin)


def phase(xy,m):
    """Projected m=2 mass harmonic. Signed flux allowed for measured maps."""
    x,y = np.asarray(xy).T
    r = np.hypot(x,y)
    if not np.all(r>0) or not np.isfinite(m).all() or np.sum(m)<=0:
        raise ValueError('Invalid annulus')
    return 2*(m@(((x-1j*y)/r)**2))/np.sum(m)


def angle(c):
    """Axis modulo 180 degrees, undefined in the zero-amplitude limit."""
    if not np.isfinite(c) or abs(c)<1.e-12:
        raise ValueError('No measurable axis')
    return -np.angle(c,deg=True)/2


def measure(x,v,m,halo,weights,edges,reference):
    """Projected gas and three-dimensional halo shell phases about the same centre."""
    rot,coherence = frame(x,v,m,reference)
    disc = np.asarray(x)@rot.T
    r = np.hypot(*disc[:,:2].T)
    hc = estimate(np.asarray(halo)@rot.T,weights,edges)
    rows = []
    for (c,n),lo,hi in zip(hc,edges[:-1],edges[1:],strict=True):
        use = (r>lo)&(r<=hi)
        g = phase(disc[use,:2],np.asarray(m)[use])
        rows.append(dict(gas_amp=abs(g),halo_amp=abs(c),neff=n,spin=coherence,
                         gas_deg=angle(g),halo_deg=angle(c),relative_deg=angle(c*g.conjugate())))
    return rows
