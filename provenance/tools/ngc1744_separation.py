"""Velocity-blind lower and upper bounds for a robust linear LOS contrast."""
import numpy as np
from scipy.optimize import minimize

from ngc1744_lopsided import SCALES, response, sensitivity
from ngc1744_robust import robust
from ngc1744_noise import beam_covariance, propagate


def separate(q, control, covariance):
    """Maximize the worst signed gap at unit noise over linear statistics."""
    q, control, cov = map(np.asarray,(q,control,covariance))
    if (q.ndim!=2 or control.ndim!=2 or q.shape[1]!=control.shape[1]
            or min(len(q),len(control))<1 or cov.shape!=(q.shape[1],)*2
            or not all(np.isfinite(a).all() for a in (q,control,cov))
            or not np.allclose(cov,cov.T,atol=1e-15)):
        raise ValueError("Inconsistent model vectors or covariance")
    if not q.shape[1]:
        return dict(status="no_common_triplets")
    eig = np.linalg.eigvalsh(cov)
    if eig[0]<=1e-12*eig[-1]:
        return dict(status="singular_or_ill_conditioned")
    chol = np.linalg.cholesky(cov)
    gaps = (q[:,None]-control).reshape(-1,q.shape[1])
    white = np.linalg.solve(chol,gaps.T).T
    scale = np.linalg.norm(white,axis=1).max()
    cold = float(np.linalg.norm(white[0]))
    # Every convex combination gives an upper bound by Cauchy-Schwarz.
    # The worst gap in its direction gives an independently checkable lower bound.
    n = len(white)
    x = np.full(n,1./n)
    if scale>0 and n>1:
        a = white/scale
        fit = minimize(lambda t: .5*np.sum((t@a)**2),x,jac=lambda t:a@(t@a),
                       method="SLSQP",bounds=[(0.,1.)]*n,
                       constraints=dict(type="eq",fun=lambda t:t.sum()-1,
                                        jac=lambda t:np.ones(n)),
                       options=dict(ftol=1e-14,maxiter=500))
        if np.isfinite(fit.x).all() and np.clip(fit.x,0,1).sum()>0:
            x = np.clip(fit.x,0,1)
            x /= x.sum()
    point = x@white
    upper = min(cold,float(np.linalg.norm(point)))
    weights = np.zeros(q.shape[1])
    if upper>0:
        weights = np.linalg.solve(chol.T,point/np.linalg.norm(point))
        if np.min(gaps@weights)<=0:
            weights.fill(0.)
    lower = float(np.min(gaps@weights))
    return dict(status="bounded" if upper-lower<=1.e-6*max(1.,scale) else "loose_bounds",
                cold_at_unit_noise=cold,lower_at_unit_noise=lower,upper_at_unit_noise=upper,
                weights=weights.tolist())


def forecast(rows,points,weights,valid,beam):
    # LOS sums are linear, so their covariance is independent of the imposed speed.
    noise = {}
    for label,cov in (("independent",(weights@weights.T).toarray()),
                      ("beam",beam_covariance(points,beam,weights))):
        moments = propagate(np.zeros(len(valid)),valid,cov)
        noise[label] = moments["los_cov"]
        radii = moments["triplets_kpc"]
    table = {(r["morphology"],r["control"],r["sigma_kms"],r["radial_kms"],r["middle_kpc"]):r
             for r in rows}
    if len(table)!=len(rows):
        raise ValueError("Repeated scenario")
    scenarios = sorted({key[2:4] for key in table})
    if not scenarios or scenarios[0]!=(0.,0.):
        raise ValueError("Missing cold control")
    models = sorted({key[:2] for key in table})
    keep = np.array([all(table[m+c+(mid,)]["smoothed_gap_los_kms"] is not None
                         for m in models for c in scenarios) for mid in radii[:,1]],dtype=bool)
    matrix = response(points,weights,radii[keep])
    results = []
    for m in models:
        def curves(name):
            return np.array([[table[m+c+(mid,)][name+"_smoothed_los_kms"]
                              for mid in radii[keep,1]] for c in scenarios])
        for label,cov in noise.items():
            result = separate(curves("qumond"),curves("control"),cov[np.ix_(keep,keep)])
            if "weights" in result:
                result.update(sensitivity(result["weights"],matrix,result["lower_at_unit_noise"]))
                result["reoptimized"] = [
                    robust(curves("qumond"),curves("control"),cov[np.ix_(keep,keep)],
                           matrix,amp,result) for amp in (1.,3.,5.)]
            results.append(dict(morphology=m[0],control=m[1],noise=label,**result))
    return dict(m1_scales_arcsec=SCALES,m1_response=matrix.tolist(),
                triplets_kpc=radii[keep].tolist(),sigma_and_flow_kms=scenarios,results=results,
                covariance_at_unit_noise={k:v[np.ix_(keep,keep)].tolist() for k,v in noise.items()})
