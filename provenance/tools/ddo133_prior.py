"""Worst classification accuracy over unknown global DDO 133 halo offset weights."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr
from ddo133_jointprob import classify, tests
from ddo133_mixture import RESULTS, R, COLUMNS, read_rows, write_csv, data, ALL, load
from ddo133_joint import OFFSETS


def game(d):
    # d[j] is the difference between Q and halo j in each bin.
    # Outside this finite window choose a class by fair coin.
    p = np.full(len(d),1/len(d))
    eps = np.maximum(abs(d).max(0),1.e-16)
    best = .5
    upper = 1.
    witness = p.copy()
    for smooth in (.02,.001,.00005):
        def objective(weights):
            u = weights@d
            r = np.hypot(u,smooth*eps)
            return r.sum(),d@(u/r)
        fit = minimize(objective,p,jac=True,method="SLSQP",bounds=[(0.,1.)]*len(d),
                       constraints=dict(type="eq",fun=lambda x:x.sum()-1,jac=lambda x:np.ones_like(x)),
                       options=dict(ftol=1.e-12,maxiter=150))
        if not fit.success:
            raise ValueError(fit.message)
        p = np.maximum(fit.x,0)
        p /= p.sum()
        u = p@d
        rule = u/np.hypot(u,smooth*eps)
        best = max(best,.5+.25*(d@rule).min())
        cost = .5+.25*abs(u).sum()
        if cost < upper:
            upper,witness = cost,p.copy()
    assert best<=upper+1.e-10
    return best,upper,witness


def robust(q,h):
    n,k,_ = h.shape
    pooled = np.vstack((q,h.reshape(-1,6)))
    centre = .5*(q.mean(0)+h.mean((0,1)))
    pooled -= centre
    weights = np.repeat([1/n,1/(n*k)],[n,n*k])
    axes = np.linalg.eigh((pooled.T*weights)@pooled)[1][:,-2:]
    a,b = (pooled@axes).T
    def bins(x):
        return np.diff(ndtr(np.arange(x.min()-6,x.max()+6.1,.1)[:,None]-x),axis=0)
    x,y = bins(a),bins(b)
    common = x[:,:n]@y[:,:n].T
    d = np.stack([((common-x[:,n+j::k]@y[:,n+j::k].T)/n).ravel() for j in range(k)])
    d = np.ascontiguousarray(d[:,abs(d).max(0)>1.e-14])
    lo,projected,p = game(d)
    result = classify(q,h.reshape(-1,6),.05,np.tile(p/n,n))
    hi = result["upper6"]
    assert lo<=hi+1.e-10 and projected-lo<.002
    return dict(guarantee=lo,witness_upper=hi,bin_gap=projected-lo),p


def run(root,job,out):
    tests()
    q0 = np.zeros((1,6))
    h0 = np.vstack((q0, [2.,0.,0.,0.,0.,0.]))
    for p0 in (0.,.25,1.):
        trial = classify(q0,h0,.05,[1-p0,p0])
        exact = .5+p0*(ndtr(1.)-.5)
        assert trial["lower6"]-1.e-12<=exact<=trial["upper6"]+1.e-12
    a,b,p = game(np.array([[.4,-.4],[-.2,.2]]))
    np.testing.assert_allclose([a,b,p[0]],[.5,.5,1/3],atol=1.e-6)
    if job:
        v = load(root,job)[1]
        parent = root/"ddo133_jointprob_1753941"
    else:
        v = data(root,1753559)[0]["fine","assigned"][:,ALL.index("point"),0][None]
        parent = RESULTS/"ddo133_jointprob_1753939"
    err = read_rows(RESULTS/"ddo133_errors_1753697/products/errors.csv")
    np.testing.assert_array_equal([float(t["radius_arcsec"]) for t in err],R)
    s = np.array([float(t["err_Vc_kms"]) for t in err])
    prior = read_rows(parent/"products/bounds.csv")
    summary,weights = [],[]
    for rho in (0.,.5,.9):
        c = np.outer(s,s)*rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
        z = v.reshape(-1,19,6)@np.linalg.inv(np.linalg.cholesky(c)).T
        for family,cols in COLUMNS.items():
            q,h = z[:,0],z[:,cols]
            flat = h.reshape(-1,6)
            check = classify(q,flat,.05,np.full(len(flat),1/len(flat)))
            ref, = [t for t in prior if (t["mesh"],int(t["nodes"]),float(t["rho"]),t["halo"],float(t["step"]))
                    ==("fine",len(v),rho,family,.05)]
            for key in ("lower6","upper6"):
                np.testing.assert_allclose(check[key],float(ref[key]),atol=1.e-9,rtol=0.)
            b,p = robust(q,h)
            key = dict(halo=family,nodes=len(v),rho=rho)
            summary.append(dict(**key,**b,equal_lo=ref["combined_lo"],equal_hi=ref["combined_hi"]))
            for j,(ds,dc) in enumerate(OFFSETS):
                weights.append(dict(**key,stellar=ds,concentration=dc,weight=p[j]))
    out.mkdir()
    write_csv(out/"summary.csv",summary)
    write_csv(out/"weights.csv",weights)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
