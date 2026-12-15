"""Minimax log-force approximation with nonincreasing spherical shell density."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from ddo133_shelltest import R,RADII,read,write_csv,FACTOR,compare,USED


def fit(r,g,q):
    # Normalized enclosed mass and volume with the origin appended.
    vol=np.r_[0.,(r/r[-1])**3]
    unit=q[-1]*r[-1]**2
    y=np.r_[0.,q*r**2/unit]
    b=np.r_[0.,g*r**2/unit]
    def trial(e):
        s=10**e
        low=np.maximum.accumulate(y/s-b)
        high=y*s-b
        hull=[]
        for k in range(len(vol)):
            while len(hull)>1:
                i,j=hull[-2:]
                if (low[j]-low[i])*(vol[k]-vol[j])>(low[k]-low[j])*(vol[j]-vol[i]):
                    break
                hull.pop()
            hull.append(k)
        m=np.interp(vol,vol[hull],low[hull])
        return m,high,hull
    lo,hi=0.,1.
    for _ in range(52):
        mid=.5*(lo+hi)
        m,high,_=trial(mid)
        if np.all(m<=high):
            hi=mid
        else:
            lo=mid
    m,high,hull=trial(hi)
    assert np.all(m<=high)
    rho=np.diff(m)/np.diff(vol)
    assert min(rho)>=-1e-10 and np.max(np.diff(rho))<1e-10
    # Check both sides of a nonzero optimum with independent shell LP.
    basis=np.minimum.outer(vol[1:],vol[1:])
    for eps in [hi+1e-6,hi-1e-6]:
        if eps<0:
            continue
        bounds=np.r_[y[1:]*10**eps-b[1:],b[1:]-y[1:]/10**eps]
        res=linprog(np.zeros(len(r)),A_ub=np.vstack([basis,-basis]),b_ub=bounds,
                    method="highs",options={"primal_feasibility_tolerance":1e-10})
        assert res.status==(0 if eps>hi else 2),(res.status,eps,hi)
    total=g+m[1:]*unit/r**2
    np.testing.assert_allclose(max(abs(np.log10(total/q))),hi,atol=1e-11)
    return hi,total,m[1:]*unit*FACTOR,rho*unit*FACTOR/(4*np.pi*r[-1]**3/3)


def main(base,out):
    data=read(base/"ddo133_maprar_1754558/products/rar.csv")
    result,rows=[],[]
    for k in range(9):
        group=[s for s in data if int(s["view"])==k]
        np.testing.assert_array_equal([float(s["ring"]) for s in group],RADII)
        g,q=[np.array([float(s[x]) for s in group]) for x in ("bar","qumond")]
        for tag,mask in (("all",np.ones(len(R),bool)),("broad",USED)):
            e,total,m,rho=fit(R[mask],g[mask],q[mask])
            pred=q.copy()
            pred[mask]=total
            f,b=compare(q,pred)
            result.append(dict(view=k,selection=tag,minimum_dex=e,broad_force=f,broad_bend=b,
                               speed_fraction_bound=10**(e/2)-1))
            for i,a in enumerate(RADII[mask]):
                rows.append(dict(view=k,selection=tag,arcsec=a,mass=m[i],density=rho[i],
                                 residual=np.log10(total[i]/q[mask][i])))
    out.mkdir()
    write_csv(out/"summary.csv",result)
    write_csv(out/"shells.csv",rows)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
