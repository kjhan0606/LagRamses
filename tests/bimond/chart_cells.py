"""Conservative cell and face representation of linear longitudinal BIMOND modes."""
import numpy as np


def geometry(mode, mesh):
    """Cell averages of a cosine and upper-face averages of its longitudinal sine."""
    m = np.asarray(mode)
    if (type(mesh) is not int or mesh<4 or m.shape!=(3,) or m.dtype.kind not in "iu"
            or not m.any() or np.any(abs(m.astype(float))>=mesh/2)):
        raise ValueError("Require a nonzero periodic mode below each Nyquist limit")
    m = m.astype(float)
    length = np.linalg.norm(m)
    z,y,x = np.ogrid[:mesh,:mesh,:mesh]
    phase = 2*np.pi*(m[0]*(x+.5)+m[1]*(y+.5)+m[2]*(z+.5))/mesh
    factors = np.sinc(m/mesh)
    window = np.prod(factors)
    cells = window*np.cos(phase)
    faces = np.stack([m[j]/length*window/factors[j]*np.sin(phase+np.pi*m[j]/mesh)
                      for j in range(3)],axis=-1)
    return cells,faces


def divergence(faces):
    """XYZ face components at upper faces on a periodic ZYX array."""
    n = len(faces)
    if faces.shape!=(n,n,n,3) or not np.isfinite(faces).all():
        raise ValueError("Invalid face field")
    return n*sum(faces[...,j]-np.roll(faces[...,j],1,axis=2-j) for j in range(3))


def realize(mode,mesh,state,force):
    """One real basis combination in a unit box. Preserve sector order."""
    state,force = np.asarray(state,float),np.asarray(force,float)
    if state.shape!=(12,) or force.shape!=(2,) or not np.isfinite(np.r_[state,force]).all():
        raise ValueError("Invalid linear state")
    cells,faces = geometry(mode,mesh)
    wave = 2*np.pi*np.linalg.norm(mode)
    result = []
    for j in range(2):
        shift,drift,acc = (faces*v for v in (state[j],state[2+j],force[j]))
        count = -divergence(shift)
        rate = -divergence(drift)
        for actual,amp in ((count,state[j]),(rate,state[2+j]),(-divergence(acc),force[j])):
            np.testing.assert_allclose(actual,-wave*amp*cells,atol=1.e-12*max(1.,abs(wave*amp)),rtol=0.)
        result.append(dict(count=count,count_rate=rate,displacement=shift,drift=drift,acceleration=acc))
    return result
