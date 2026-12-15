"""Signs of paired DDO 154 residuals for a continuum of ring covariances."""
from math import comb

import numpy as np


def projected_gap(rows, cov0, cov1, obs, q, n):
    """Return determinant-scaled gaps in the basis (1-t)^(d-j) t^j, without binomials."""
    left, right = (rows @ c @ rows.T for c in (cov0,cov1))
    basis = np.linalg.solve(np.linalg.cholesky(left),np.eye(len(rows)))
    mu, axes = np.linalg.eigh(basis @ right @ basis.T)
    if not np.isfinite(mu).all() or mu.min()<=0:
        raise ValueError("Singular projected covariance")
    project = axes.T @ basis @ rows
    # The data quadratic cancels. Columns correspond to rotation and circular speeds.
    delta = (project @ (q-n))[:,None] * (project @ (2*obs-q[:,None]-n[:,None]))
    factors = [np.array([1.,value]) for value in mu]
    numerator = np.zeros((len(rows),2))
    denominator = np.ones(1)
    for i in range(len(rows)):
        denominator = np.convolve(denominator,factors[i])
        coeff = np.ones(1)
        for j,factor in enumerate(factors):
            if i!=j:
                coeff = np.convolve(coeff,factor)
        numerator += coeff[:,None]*delta[i]
    return numerator,denominator


def grid_curves(weights, covariances, vr, vc, qumond, nfw):
    """Return sign polynomials in Bernstein form at the two log-speed endpoints."""
    w = np.asarray(weights,float)
    cov = np.asarray(covariances,float)
    speeds = np.asarray([vr,vc,qumond,nfw],float)
    if (w.shape!=(2,7) or cov.shape!=(2,7,7) or speeds.shape!=(4,7)
            or not all(np.isfinite(v).all() for v in (w,cov,speeds)) or speeds.min()<=0
            or np.linalg.matrix_rank(w)!=2 or not np.allclose(w.sum(axis=1),0.,rtol=0.,atol=1.e-11)
            or not np.allclose(cov,cov.transpose(0,2,1),rtol=1.e-12,atol=0.)
            or np.any(np.linalg.eigvalsh(cov)<=0)):
        raise ValueError("Invalid DDO 154 covariance mixture")
    rot,circ,q,n = 2*np.log10(speeds)
    obs = np.column_stack((rot,circ))
    shape = np.diff(np.eye(7),axis=0)
    curves = {}
    for key,rows in (("shape",shape),("bends",w)):
        numerator,denominator = projected_gap(rows,*cov,obs,q,n)
        # Verify the signed distance at both endpoints and one interior covariance
        # directly in the original ring contrasts, without the spectral basis.
        for t in (0.,.5,1.):
            c = rows @ ((1-t)*cov[0]+t*cov[1]) @ rows.T
            def loss(model):
                y = rows @ (obs-model[:,None])
                return (y*np.linalg.solve(c,y)).sum(axis=0)
            def value(a):
                return sum(row*t**i*(1-t)**(len(a)-1-i) for i,row in enumerate(a))
            np.testing.assert_allclose(value(numerator)/value(denominator),loss(n)-loss(q),
                                       atol=1.e-9,rtol=1.e-9)
        curves[key] = numerator,denominator
    # At every t, the component orthogonal to the bends is the difference
    # of the two squared distances. Use the same positive denominator.
    a,b = curves["shape"]
    c,d = curves["bends"]
    other = np.column_stack([np.convolve(x,d)-np.convolve(y,b) for x,y in zip(a.T,c.T)])
    def bernstein(coeff):
        return coeff / np.array([comb(len(coeff)-1,i) for i in range(len(coeff))])[:,None]
    return dict(shape=bernstein(a),bends=bernstein(c),other_shape=bernstein(other))


def subdivide(curves,depth):
    """Halve all Bernstein segments in parallel by de Casteljau subdivision."""
    parts = np.asarray(curves,float)[:,None,:,:]
    for _ in range(depth):
        left,right = [parts[:,:,0]],[parts[:,:,-1]]
        for _ in range(parts.shape[2]-1):
            parts = (parts[:,:,1:]+parts[:,:,:-1])*.5
            left.append(parts[:,:,0])
            right.append(parts[:,:,-1])
        halves = np.stack([np.stack(left,axis=2),np.stack(right[::-1],axis=2)],axis=2)
        parts = halves.reshape(len(curves),-1,len(left),2)
    return parts
