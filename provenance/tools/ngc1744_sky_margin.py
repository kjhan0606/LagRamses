"""A common velocity contrast across independently varied photometric inputs."""
import numpy as np
from scipy.optimize import linprog

from ngc1744_beam_null import RADII, contrast_weights


def margin(q, halo, radial):
    """Maximise the worst gap for bounded additive errors per smoothed LOS sample."""
    q,halo,radial = (np.asarray(x,float) for x in (q,halo,radial))
    if (any(x.ndim!=2 or not np.isfinite(x).all() for x in (q,halo,radial))
            or min(len(q),len(halo))==0 or q.shape[1]!=halo.shape[1]
            or len(radial)!=q.shape[1]):
        raise ValueError("Invalid scenario vectors")
    if not len(radial):
        return dict(status="no_common_triplets")
    if np.linalg.matrix_rank(radial)!=len(radial):
        raise ValueError("Dependent triplets")
    # Each radial weight multiplies the sum of two opposite sector means.
    # z bounds its absolute value. 2 sum(z) <= 1 gives unit LOS response.
    n,r = radial.shape
    diff = (q[:,None]-halo).reshape(-1,n)
    scale = np.max(np.abs(diff)) or 1.
    a = np.zeros((2*r+1+len(diff),n+r+1))
    a[:r,:n],a[r:2*r,:n] = radial.T,-radial.T
    a[:r,n:-1] = a[r:2*r,n:-1] = -np.eye(r)
    a[2*r,n:-1] = 2.
    a[2*r+1:,:n],a[2*r+1:,-1] = -diff/scale,1.
    b = np.zeros(len(a))
    b[2*r] = 1.
    fit = linprog(np.r_[np.zeros(n+r),-1.],A_ub=a,b_ub=b,bounds=(None,None),
                  method="highs")
    if not fit.success:
        raise ValueError(fit.message)
    w = fit.x[:n]
    w = w/max(1.,2*np.linalg.norm(w@radial,1))
    lo,hi = float(min(q@w)),float(max(halo@w))
    gap = lo-hi
    # A convex combination of pair differences bounds their minimum.
    # Any ring vector mapping to that combination supplies an upper bound.
    mixture = np.maximum(0.,-fit.ineqlin.marginals[2*r+1:])
    mixture /= mixture.sum()
    y = fit.ineqlin.marginals[:r]-fit.ineqlin.marginals[r:2*r]
    y *= -scale
    y += np.linalg.lstsq(radial,mixture@diff-radial@y,rcond=None)[0]
    upper = float(np.max(np.abs(y))/2)
    tol = 1e-8*scale
    if not np.isfinite(upper) or upper+tol<gap:
        raise ValueError("Inconsistent margin bounds")
    result = dict(status="abstain",gap_lower_kms=max(0.,gap),gap_upper_kms=upper)
    if gap>tol:
        result.update(status="separated" if upper-gap<=tol else "positive_lower_bound",
                      triplet_weights=w.tolist(),ring_sum_weights=(w@radial).tolist(),
                      qumond_above_kms=(lo+hi)/2,strict_per_sample_limit_kms=gap/2,
                      limiting_q=int(np.argmin(q@w)),limiting_nfw=int(np.argmax(halo@w)))
    return result


def forecast(tables, cases):
    indices,coeff = contrast_weights(np.log10(RADII),2)
    radial = np.zeros((len(indices),len(RADII)))
    radial[np.arange(len(indices))[:,None],indices] = coeff
    labels = [name+"/"+case for name in tables for case in cases]
    predictions = {}
    for name,rows in tables.items():
        for row in rows:
            key = (name+"/"+row["case"],row["morphology"],float(row["middle_kpc"]))
            if (key in predictions or row["control"]!="nfw" or float(row["sigma_kms"])!=0
                    or float(row["radial_kms"])!=0):
                raise ValueError("Unexpected sky scenario")
            predictions[key] = [float(row[m+"_smoothed_los_kms"]) if row[m+"_smoothed_los_kms"]!="" else np.nan
                                for m in ("qumond","control")]
    expected = {(label,m,r) for label in labels for m in ("resolved","circular") for r in RADII[indices[:,1]]}
    if set(predictions)!=expected:
        raise ValueError("Incomplete sky scenarios")
    result = dict(scenarios=labels,radii_kpc=RADII.tolist())
    for morph in ("resolved","circular"):
        values = np.array([[predictions[label,morph,r] for r in RADII[indices[:,1]]] for label in labels])
        keep = np.isfinite(values).all(axis=(0,2))
        q,h = values[:,keep,:].transpose(2,0,1)
        result[morph] = dict(triplets_kpc=RADII[indices[keep]].tolist(),
                             cross_min_kms=(q.min(axis=0)-h.max(axis=0)).tolist(),
                             cross_max_kms=(q.max(axis=0)-h.min(axis=0)).tolist(),
                             **margin(q,h,radial[keep]))
    return result
