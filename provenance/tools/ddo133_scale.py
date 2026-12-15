"""Conditional speed-scale sensitivity in DDO 133 at fixed mass maps."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtr, ndtri
from ddo133_baryon_inputs import INCLINATION_DEG
from ddo133_response import data, R, SOURCES, COLUMNS, ALL, MESHES, write_csv, read_rows

REF = Path("provenance/results/ddo133_errors_1753697/products")
S0 = np.sin(np.deg2rad(INCLINATION_DEG))
D90 = 2*ndtri(.9)


def minimum(q,h,width,common=False):
    """Shortest distance between two segments in whitened speed space."""
    lo = np.sin(np.deg2rad(INCLINATION_DEG-width))/S0
    hi = np.sin(np.deg2rad(INCLINATION_DEG+width))/S0
    if common:
        return np.linalg.norm(q-h,axis=1)*lo,lo,lo
    # A nonzero optimum lies on an edge by homogeneity. A zero distance
    # also extends to an edge by scaling both factors toward the origin.
    dot = (q*h).sum(axis=1)
    h2,q2 = (np.sum(x*x,axis=1) for x in (h,q))
    choices = []
    for a in (lo,hi):
        choices.extend([(a,np.clip(a*dot/h2,lo,hi)),(np.clip(a*dot/q2,lo,hi),a)])
    x,y = np.stack([np.broadcast_arrays(a,b) for a,b in choices],axis=1)
    d = np.linalg.norm(q*x[...,None]-h*y[...,None],axis=-1)
    j = d.argmin(axis=0),np.arange(len(q))
    return d[j],x[j],y[j]


def first_loss(q,h):
    left,right = np.zeros(len(q)),np.full(len(q),10.)
    never = minimum(q,h,right)[0]>=D90
    absent = minimum(q,h,left)[0]<D90
    for _ in range(36):
        mid = (left+right)/2
        keep = minimum(q,h,mid)[0]>=D90
        left,right = np.where(keep,mid,left),np.where(keep,right,mid)
    return np.where(absent,0.,np.where(never,np.inf,right))


def run(root,job,out):
    fields,_ = data(root,job)
    error = read_rows(REF/"errors.csv")
    np.testing.assert_array_equal([float(x["radius_arcsec"]) for x in error],R)
    sigma = np.array([float(x["err_Vc_kms"]) for x in error])
    baseline = read_rows(REF/"power.csv")
    rows,critical = [],[]
    for mesh in MESHES:
        v = fields[mesh,"assigned"][:,ALL.index("point"),0]
        for family,cols in COLUMNS.items():
            for mode in ("matched","iorio0"):
                ids = np.array([i for i,s in enumerate(SOURCES) if mode=="matched" or s[1:3]==("iorio",0)])
                for rho in (0.,.5,.9):
                    c = np.outer(sigma,sigma)*rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
                    w = np.linalg.inv(np.linalg.cholesky(c))
                    q = np.repeat(v[ids,0],9,axis=0)@w.T
                    h = v[ids,cols].reshape(-1,6)@w.T
                    ref, = [r for r in baseline if r["mesh"]==mesh and r["mode"]==mode and
                            r["halo"]==family and r["metric"]=="full" and float(r["rho"])==rho]
                    key = dict(mesh=mesh,halo=family,mode=mode,rho=rho)
                    loss = first_loss(q,h)
                    critical.append(dict(**key,pairs=len(loss),below_at_zero=int((loss==0).sum()),
                                         first_deg=loss.min(),median_deg=np.median(loss),
                                         retained_at_10=int(np.isinf(loss).sum())))
                    previous = np.inf
                    for width in (0.,.25,.5,1.,2.,3.,5.,10.):
                        d,x,y = minimum(q,h,width)
                        same = minimum(q,h,width,True)[0]
                        if (d>same+1.e-10).any() or (d>previous+1.e-10).any():
                            raise ValueError("Nested bounds violated")
                        previous = d
                        if width==0:
                            np.testing.assert_allclose(d.min(),float(ref["minimum"]),atol=1.e-11,rtol=0.)
                            assert (d>=D90).sum()==int(ref["n90"])
                        i = d.argmin()
                        angles = np.rad2deg(np.arcsin(S0*np.array([x[i],y[i]])))
                        rows.append(dict(**key,width=width,pairs=len(d),n90=(d>=D90).sum(),
                                         shared_n90=(same>=D90).sum(),p_min=ndtr(d[i]/2),
                                         shared_min=ndtr(same.min()/2),source=ids[i//9],offset=i%9,
                                         i_q=angles[0],i_h=angles[1]))
    out.mkdir()
    write_csv(out/"bounds.csv",rows)
    write_csv(out/"critical.csv",critical)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
