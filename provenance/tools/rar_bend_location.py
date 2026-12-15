"""Classify the dominant signed chord residual within each frozen pair."""
import numpy as np

from rar_zoom_equal_gbar import design

LABELS = ("inner_up", "inner_down", "outer_up", "outer_down")


def windows(r, weights):
    """Recover unscaled log-chord residuals from the original balanced rows."""
    r = np.asarray(r, float)
    if r.ndim != 1 or np.any(r <= 0) or not np.isfinite(r).all() or np.any(np.diff(r) <= 0):
        raise ValueError("Invalid ring grid")
    indices, pairs, maps = [], [], []
    for row in weights:
        idx = np.flatnonzero(row)
        if len(idx) != 6:
            raise ValueError("Expected two disjoint triples")
        indices.append(idx[[1,4]])
        pairs.append(dict(inner_kpc=r[idx[:3]], outer_kpc=r[idx[3:]]))
        raw = design(r, pairs[-1:])
        maps.append(np.stack((-raw[0]*(r <= r[idx[2]]), raw[0]*(r >= r[idx[3]]))))
    np.testing.assert_allclose(weights, design(r, pairs, balance=True), atol=1e-13, rtol=0)
    return r[indices], np.array(maps)


def labels(lower, upper):
    # Signs of inner+outer and inner-outer identify the larger absolute residual.
    # The four cones meet at ties. Never resolve a tie by row ordering.
    result = []
    for lo, hi in zip(lower, upper, strict=True):
        plus, minus = np.where(lo > 1e-12, 1, np.where(hi < -1e-12, -1, 0))
        result.append({(1,1):LABELS[0], (-1,-1):LABELS[1],
                       (1,-1):LABELS[2], (-1,1):LABELS[3]}.get((plus,minus)))
    return result


def locate(r, w, q, v, err, gap, envelope):
    """Use a rectangular speed interval and a continuous halo domain separately."""
    r, q, v, err = (np.asarray(a, float) for a in (r,q,v,err))
    if (not np.isfinite([q,v,err]).all() or np.any(q<=0) or np.any(v<=err) or np.any(err<=0)):
        raise ValueError("Invalid speed interval")
    centers, chords = windows(r, w)
    tests = np.array([[1.,1.],[1.,-1.]]) @ chords
    matrix = np.concatenate((chords,tests), axis=1).reshape(-1,len(r))
    def project(speed):
        return matrix @ (2*np.log10(speed)-np.log10(r))
    qm, obs = project(q), project(v)
    # Apply each signed linear functional directly, retaining shared ring errors.
    limits = [obs+2*np.sum(matrix*np.log1p(s*np.sign(matrix)*err/v), axis=1)/np.log(10)
              for s in (-1,1)]
    nfw = qm-gap@matrix.T
    delta = envelope(matrix)
    nx, ny = delta.shape[:2]
    low, high = np.full_like(qm,np.inf), np.full_like(qm,-np.inf)
    for a in (0,1):
        for b in (0,1):
            corner = nfw[a:a+nx,b:b+ny]
            low = np.minimum(low, (corner-delta).min(axis=(0,1)))
            high = np.maximum(high, (corner+delta).max(axis=(0,1)))
    def report(lo,hi):
        lo,hi = lo.reshape(-1,4), hi.reshape(-1,4)
        if not np.isfinite([lo,hi]).all() or np.any(lo>hi):
            raise ValueError("Invalid bend limits")
        return dict(dominant=labels(lo[:,2:],hi[:,2:]),
                    inner_outer_dex=np.stack((lo[:,:2],hi[:,:2]), axis=-1).tolist(),
                    sum_difference_dex=np.stack((lo[:,2:],hi[:,2:]), axis=-1).tolist())
    return dict(centers_kpc=centers.tolist(), qumond=report(qm,qm), observed=report(obs,obs),
                observed_box=report(*limits), nfw_domain=report(low,high))
