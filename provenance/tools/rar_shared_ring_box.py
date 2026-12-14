"""Joint log-acceleration bend feasibility with one speed interval per physical ring."""
import numpy as np
from scipy.optimize import linprog


def minimize_residual(weights, discrepancy, low, high):
    """Minimize ||W x - d||_infinity. A feasible x and a dual vector bound the optimum."""
    w, d, lo, hi = [np.asarray(x, float) for x in (weights, discrepancy, low, high)]
    if (w.ndim != 2 or not w.size or w.shape != (d.size, lo.size) or d.ndim != 1
            or lo.ndim != 1 or lo.shape != hi.shape or np.any(lo > hi)
            or not all(np.isfinite(x).all() for x in (w,d,lo,hi))):
        raise ValueError("Invalid shared-ring bounds")
    m, n = w.shape
    result = linprog(np.r_[np.zeros(n),1.], A_ub=np.c_[np.vstack([w,-w]),-np.ones(2*m)],
                     b_ub=np.r_[d,-d], bounds=[*zip(lo,hi),(0,None)], method="highs",
                     options={"primal_feasibility_tolerance":1.e-10,"dual_feasibility_tolerance":1.e-10})
    if not result.success:
        raise ValueError(result.message)
    shift = np.clip(result.x[:-1],lo,hi)
    upper = np.max(abs(w@shift-d))
    # For any ||y||_1 <= 1, y.d - max_box y.Wx is a lower bound.
    y = result.ineqlin.marginals[:m] - result.ineqlin.marginals[m:]
    y /= max(1.,abs(y).sum())
    c = y@w
    lower = max(0.,y@d-np.maximum(c*lo,c*hi).sum())
    if not np.isfinite([upper,lower,result.fun]).all() or not -1.e-12 <= upper-lower <= 1.e-8:
        raise ValueError("Unverified shared-ring optimum")
    separate = max(0., np.max(d-np.maximum(w*lo,w*hi).sum(axis=1)),
                   np.max(np.minimum(w*lo,w*hi).sum(axis=1)-d))
    status = "compatible" if upper <= 1.e-9 else "incompatible" if lower > 1.e-9 else "unresolved"
    return dict(status=status, lower_dex=float(lower), upper_dex=float(upper),
                separate_floor_dex=float(separate), witness_shift_dex=shift.tolist(), dual_weights=y.tolist())


def shared_box(pairs):
    """Keep the input pair order and a fixed halo column for the entire rotation curve."""
    if not pairs:
        return None
    obs = [p["observation"] for p in pairs]
    rings = {}
    for row in obs:
        for r,v,e in zip(row["radii_kpc"],row["v_km_s"],row["errors_km_s"],strict=True):
            if not (np.isfinite([r,v,e]).all() and r>0 and v>e>0 and rings.setdefault(r,(v,e))==(v,e)):
                raise ValueError("Inconsistent shared speed or error")
    radii = sorted(rings)
    v,e = np.array([rings[r] for r in radii]).T
    w = np.zeros((len(obs),len(radii)))
    for j,row in enumerate(obs):
        idx = np.searchsorted(radii,row["radii_kpc"])
        if len(np.unique(idx))!=6 or len(idx)!=6:
            raise ValueError("Expected six distinct radii")
        w[j,idx] = row["weights"]
    observed = w@(2*np.log10(v)-np.log10(radii))
    np.testing.assert_allclose(observed,[p["observed_dex"] for p in obs],rtol=0,atol=1.e-12)
    limits = 2*np.log1p(np.array([[-1.],[1.]])*e/v)/np.log(10)
    predictions = np.array([[p["qumond_dex"],*p["nfw_dex"]] for p in pairs])
    scores = [minimize_residual(w,col-observed,*limits) for col in predictions.T]
    return dict(radii_kpc=radii, qumond=scores[0], nfw=scores[1:])
