"""Two-point test of a vertical force from positive ellipsoid mixtures.

One physical pair applies to every mass, height, mesh and azimuth. Disc
parameters remain fixed at both positions. Grids share the same inputs.
All errors are signed until we quote a nonnegative bound. Units 1e-11 m/s^2.
"""
import csv
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

FLOORS = (0., .10, .20, .25, .30, .40, .60, 1.)


def save(file, rows):
    with Path(file).open("x") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load():
    with np.load("fields.npz") as data:
        r, z = data["radius"], data["z"]
        np.testing.assert_equal(data["control"], r[-2:])
        np.testing.assert_equal(data["grids"], [[64,.125],[128,.125],[64,.0625]])
        np.testing.assert_equal(data["phi"], np.arange(64)*np.pi/32)
        models = data["models"]
        np.testing.assert_equal(models, list(product([.1,.2,.4,.8],[.5,.7])))
        q, b = data["qumond"], data["newtonian"]
    assert q.shape == b.shape == (3,8,13,66,64)
    assert np.all(np.diff(r[:64])>0.) and np.all(z>0.) and np.all(np.diff(z)>0.)
    assert np.all(np.isfinite(q+b)) and np.all(q>0.) and np.all(b>0.)
    return r,z,q,b,models


def compare(a,b,free):
    # Axes are grid, gas thickness times mass, position pair, and ray.
    # Minimize over the QUMOND disc and maximize over the Newtonian
    # subtraction independently, holding each disc fixed across P,Q.
    if free:
        return a.min(axis=1)-b.max(axis=1)
    s = (3,4,2,*a.shape[2:])
    return (a.reshape(s).min(axis=2)-b.reshape(s).max(axis=2)).min(axis=1)


def scan(r,z,q,b):
    # We reserve the last two radii exclusively for the original test.
    i,j = np.where(r[:64,None]-r[None,:64] >= .50)
    delta = (r[i]-r[j])*(r[i]+r[j])
    groups = []
    for p in range(len(z)):
        for t in range(p,len(z)):
            # Equal height tests admit arbitrarily flat components.
            # Restrict unequal heights to a separation of at least 0.5 kpc.
            if 0 < z[t]-z[p] < .50:
                continue
            keep = delta >= z[t]**2-z[p]**2
            m,n = i[keep],j[keep]
            if len(m)==0:
                continue
            def margin(values):
                return (values[:,:,p][:,:,m]*z[t]-values[:,:,t][:,:,n]*z[p])/(z[t]+z[p])
            aq,ab = margin(q),margin(b)
            out = [m,n,np.full_like(m,p),np.full_like(m,t),
                   np.sqrt((z[t]**2-z[p]**2)/delta[keep])]
            for free in (True,False):
                score = compare(aq,ab,free).min(axis=-1)
                assert score.shape == (3,len(m))
                out.extend(score)
            groups.append(np.column_stack(out))
    return np.concatenate(groups).T


def check_lp(yp,yq,zp,zq):
    # Nonnegative order-preserving pair nearest to the prediction.
    # Negative forces can already be inconsistent with positive components.
    A = [[1,0,-1],[-1,0,-1],[0,1,-1],[0,-1,-1],[zq,-zp,0]]
    result = linprog([0,0,1],A_ub=A,b_ub=[yp,-yp,yq,-yq,0.],bounds=(0.,None))
    assert result.success
    np.testing.assert_allclose(result.fun,max(0.,-yp,-yq,(zq*yp-zp*yq)/(zp+zq)),atol=1.e-8)


def confirm(r,z,q,b,models,idx,free):
    m,n,p,t = idx
    yp = q[:, :, None, p, m, :] - b[:, None, :, p, m, :]
    yq = q[:, :, None, t, n, :] - b[:, None, :, t, n, :]
    same = models[:,None,0] == models[None,:,0]
    mask = np.ones_like(same) if free else same
    assert yp.shape == yq.shape == (3,8,8,64)
    score = (yp-z[p]/z[t]*yq)/(1.+z[p]/z[t])
    score[:,~mask] = np.inf
    ig,iq,ib,ia = np.unravel_index(score.argmin(),score.shape)
    k = (ig,iq,ib,ia)
    check_lp(yp[k],yq[k],z[p],z[t])
    per_grid = np.min(score,axis=(1,2,3))
    positive = np.min(yp[:,mask])>0. and np.min(yq[:,mask])>0.
    fraction = max(0.,float(np.min(1.-z[p]/z[t]*yq[:,mask]/yp[:,mask]))) if positive and t>p else ""
    return dict(RP=r[m], RQ=r[n], zP=z[p], zQ=z[t], qstar=np.sqrt((z[t]**2-z[p]**2)/(r[m]**2-r[n]**2)),
                coarse=per_grid[0], large=per_grid[1], fine=per_grid[2],
                min_margin=score[k], error_bound=max(0.,score[k]), min_fraction=fraction,
                min_YP=np.min(yp[:,mask]), min_YQ=np.min(yq[:,mask]),
                grid=ig,hq=models[iq,0],mlq=models[iq,1],hb=models[ib,0],mlb=models[ib,1],
                ray=ia,YP=yp[k],YQ=yq[k])


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    r,z,q,b,models = load()
    table = scan(r,z,q,b)
    assert np.all(np.isfinite(table))
    with Path("candidates.npz").open("xb") as f:
        np.savez_compressed(f, m_n_p_t=table[:4].astype(int), qstar=table[4],
                            free=table[5:8], common=table[8:])
    summaries = []
    for free,name,start in [(True,"independent",5),(False,"common",8)]:
        def record(ix):
            idx = tuple(table[:4,ix].astype(int))
            ans = confirm(r,z,q,b,models,idx,free)
            np.testing.assert_allclose([ans[k] for k in ("coarse","large","fine")],
                                       table[start:start+3,ix],atol=3.e-14,rtol=0.)
            return ans
        old = confirm(r,z,q,b,models,(64,65,0,2),free)
        np.testing.assert_allclose(old["min_margin"],
                                   (-.11797221593183804 if free else .046889902315709664)/1.5,atol=5.e-12)
        summaries.append(dict(gas=name, selection="previous",floor=.2,count=1,**old))
        for floor in FLOORS:
            mask = (table[4]<=floor)
            if floor > 0.:
                mask &= table[4]>0.
            indices = np.flatnonzero(mask)
            for sel,score in [("coarse",table[start]),("all",table[start:start+3].min(axis=0))]:
                ix = indices[score[indices].argmax()]
                row = dict(gas=name,selection=sel,floor=floor,count=len(indices),**record(ix))
                summaries.append(row)
                if sel=="coarse":
                    print(name, floor, "pairs",len(indices),"P,Q",row["RP"],row["zP"],row["RQ"],row["zQ"],
                          "margins", *[round(row[k],7) for k in ("coarse","large","fine")],
                          "fraction",row["min_fraction"],flush=True)
        for p in range(len(z)):
            ids = np.flatnonzero((table[2]==p)&(table[3]==p))
            ix = ids[table[start,ids].argmax()]
            summaries.append(dict(gas=name,selection="equal_height",floor=0.,count=len(ids),**record(ix)))
    save("selected.csv",summaries)
    print("Pairs, selected rows",table.shape[1],len(summaries))


if __name__ == "__main__":
    main()
