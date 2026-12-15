"""Bound Gaussian mixture recovery by binning two coordinates and retaining residuals."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtr
from ddo133_mixture import (RESULTS, R, S0, COLUMNS, read_rows, write_csv, data, ALL,
                            INCLINATION_DEG, load_curves, load, bounds)

PHI1 = np.exp(-.5)/np.sqrt(2*np.pi)


def classify(q,h,step,halo_weights=None):
    # Same affine isometry in both classes. PCA uses only noiseless predictions.
    z = np.vstack((q,h))
    weights = np.repeat([1/len(q),1/len(h)],[len(q),len(h)])
    # Fix the basis and bin edges across priors, including zero-weight rows.
    z -= .5*(q.mean(0)+h.mean(0))
    axes = np.linalg.eigh((z.T*weights)@z)[1][:,::-1]
    if halo_weights is not None:
        p = np.asarray(halo_weights)
        if p.shape!=(len(h),) or not np.isfinite(p).all() or p.min()<0 or abs(p.sum()-1)>1.e-12:
            raise ValueError("Invalid class conditional weights")
        weights[len(q):] = p/p.sum()
    x = z@axes
    grids = []
    for y in x.T[:2]:
        edges = np.arange(y.min()-7,y.max()+7+step,step)
        grids.append(np.diff(ndtr(edges[:,None]-y),axis=0))
    a,b = grids
    # Do not throw away the other four coordinates. Taylor expand their
    # unit Gaussian density to first order about zero within each cell.
    weights[len(q):] *= -1
    mass = (a*weights)@b.T
    var = np.zeros_like(mass)
    for residual in x.T[2:]:
        var += ((a*(weights*residual))@b.T)**2
    sigma = np.sqrt(var)
    ratio = np.divide(abs(mass),sigma,out=np.full_like(mass,np.inf),where=sigma>0)
    folded = abs(mass)*(2*ndtr(ratio)-1)+np.sqrt(2/np.pi)*sigma*np.exp(-.5*ratio**2)
    estimate = .5+.25*folded.sum()
    residual_error = .5*PHI1*(abs(weights)@np.sum(x[:,2:]**2,axis=1))
    spatial_error = PHI1*step**2
    tails = 2*ndtr(-7.)
    direct = .5+.25*abs(mass).sum()
    return dict(lower2=direct,approx=estimate,rem=residual_error,bin_error=spatial_error,
                lower6=max(direct,estimate-residual_error),
                upper6=min(1.,estimate+residual_error+spatial_error+tails))


def tests():
    # Known Gaussian pair, identical mixtures and arbitrary rotations.
    rng = np.random.default_rng(133)
    q = rng.normal(size=(8,6))
    b = classify(q,q[::-1],.08)
    assert b["lower6"]<=.5+1.e-12<=b["upper6"]
    for sep in (0.,.2,2.,6.):
        a = rng.normal(size=(1,6))
        a *= sep/np.linalg.norm(a) if sep else 0.
        b = classify(np.zeros_like(a),a,.05)
        assert b["lower6"]-1.e-12<=ndtr(sep/2)<=b["upper6"]+1.e-12
    # Cartesian product of a common broad nuisance and a class shift on axis 3.
    a = np.zeros((4,6))
    a[:,:2] = [[-2,1],[-2,-1],[2,1],[2,-1]]
    h = a.copy()
    h[:,2] += .1
    b = classify(a,h,.05)
    assert b["lower6"]<=ndtr(.05)<=b["upper6"] and b["lower6"]>.515


def run(root,job,out):
    tests()
    err = read_rows(RESULTS/"ddo133_errors_1753697/products/errors.csv")
    np.testing.assert_array_equal([float(t["radius_arcsec"]) for t in err],R)
    s = np.array([float(t["err_Vc_kms"]) for t in err])
    if job:
        cases = [(m,v) for m,v in zip(("base","fine"),load(root,job))]
        parent = root/"ddo133_mixture_1753928"
    else:
        fields,_ = data(root,1753559)
        v = fields["fine","assigned"][:,ALL.index("point"),0][None]
        ang = INCLINATION_DEG+np.array([-2,0,2])
        old = load_curves(root,1753736)*np.sin(np.deg2rad(ang))[:,None,None,None]/S0
        cases = [("fine",v),("base",old)]
        parent = RESULTS/"ddo133_mixture_1753925"
    prior = read_rows(parent/"products/bounds.csv")
    rows = []
    for rho in (0.,.5,.9):
        c = np.outer(s,s)*rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
        w = np.linalg.inv(np.linalg.cholesky(c))
        for mesh,v in cases:
            z = v.reshape(-1,19,6)@w.T
            for halo,cols in COLUMNS.items():
                q,h = z[:,0],z[:,cols]
                t, = [t for t in prior if (t["mesh"],int(t["nodes"]),t["halo"],float(t["rho"]),t["metric"])
                      ==(mesh,len(v),halo,rho,"full")]
                baseline = bounds(q,h)
                np.testing.assert_allclose(baseline["paired"],float(t["paired"]),atol=1.e-11,rtol=0.)
                lo,hi = float(t["lower"]),float(t["upper"])
                for step in (.1,.05):
                    b = classify(q,h.reshape(-1,6),step)
                    lo,hi = max(lo,b["lower6"]),min(hi,b["upper6"])
                    assert lo<=hi
                    rows.append(dict(mesh=mesh,nodes=len(v),halo=halo,rho=rho,step=step,
                                     **b,combined_lo=lo,combined_hi=hi))
    out.mkdir()
    write_csv(out/"bounds.csv",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
