"""Bounds for reoptimized signed contrasts with independent first-harmonic flows."""
import numpy as np
from scipy.optimize import minimize


def robust(q,control,cov,matrix,amplitude,baseline):
    """Use only after separate() validates the common rings and covariance."""
    if not np.isfinite(amplitude) or amplitude<=0:
        raise ValueError("Require a positive flow bound in km/s")
    chol = np.linalg.cholesky(cov)
    gaps = (q[:,None]-control).reshape(-1,q.shape[1])
    n = len(gaps)
    # The difference of two radius-A discs is exactly a radius-2A disc.
    modes = 2*amplitude*matrix.reshape(q.shape[1],-1)
    design = np.linalg.solve(chol,np.column_stack((gaps.T,modes)))
    scale = np.linalg.norm(design,axis=0).max()
    a = design/max(scale,1.e-30)
    start = np.zeros(a.shape[1])
    start[:n] = 1./n
    discs = np.arange(n,len(start)).reshape(-1,2)

    def jacobian(x):
        jac = np.zeros((len(discs),len(start)))
        jac[np.arange(len(discs))[:,None],discs] = -2*x[discs]
        return jac

    fit = minimize(lambda x:.5*np.sum((a@x)**2),start,jac=lambda x:a.T@(a@x),
                   method="SLSQP",bounds=[(0.,1.)]*n+[(-1.,1.)]*(len(start)-n),
                   constraints=[dict(type="eq",fun=lambda x:x[:n].sum()-1,
                                     jac=lambda x:(np.arange(len(x))<n).astype(float)),
                                dict(type="ineq",fun=lambda x:1.-np.sum(x[discs]**2,axis=1),
                                     jac=jacobian)],options=dict(ftol=1e-14,maxiter=500))
    # Restore feasibility even if the optimizer terminated early.
    x = np.clip(fit.x,-1.,1.) if np.isfinite(fit.x).all() else start.copy()
    x[:n] = np.maximum(x[:n],0.)
    x[:n] = x[:n]/x[:n].sum() if x[:n].sum()>0 else start[:n]
    x[discs] /= np.maximum(1.,np.linalg.norm(x[discs],axis=1,keepdims=True))
    point = design@x
    upper = min(float(np.linalg.norm(point)),baseline["upper_at_unit_noise"])
    candidates = [np.zeros(q.shape[1]),np.array(baseline["weights"])]
    if np.linalg.norm(point)>0:
        candidates.append(np.linalg.solve(chol.T,point/np.linalg.norm(point)))

    def margin(w):
        loss = np.linalg.norm((w@modes).reshape(-1,2),axis=1).sum()
        return float(np.min(gaps@w)-loss)

    for w in candidates:
        w /= max(1.,np.linalg.norm(chol.T@w))
    best = max(candidates,key=margin)
    lower = margin(best)
    if lower>upper+1.e-8*max(1.,upper):
        raise ArithmeticError("Inconsistent separation bounds")
    return dict(amplitude_kms=amplitude,weights=best.tolist(),
                lower_at_unit_noise=lower,upper_at_unit_noise=upper,
                status="bounded" if upper-lower<=1.e-6*max(1.,upper) else "loose_bounds")
