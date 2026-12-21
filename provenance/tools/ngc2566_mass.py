"""Bound the photometric scales for the fixed PHANGS quartet in NGC 2566."""
from itertools import combinations, product
from pathlib import Path
import csv
import sys

import numpy as np
from scipy.optimize import linprog
from phangs_ring_screen import FIELDS, common_weights, forces
from vla_angst_metadata import read_csv, write_csv


def limits(results, output):
    profile = [t for t in read_csv(results/"phangs_v4_annuli/annuli.csv") if t["galaxy"] == "NGC2566"]
    match, = read_csv(results/"phangs_rings_1800866/matches.csv")
    assert match["galaxy"] == "NGC2566"
    r = np.array([float(t["r_gal"]) for t in profile])
    sigma = np.array([[float(t[k] or "nan") for k in FIELDS] for t in profile])
    bad = np.flatnonzero(~np.all(np.isfinite(sigma) & (sigma >= 0), axis=1))
    n = bad[0] if len(bad) else len(r)
    wanted = [float(match[k]) for k in "abcd"]
    indices = [np.flatnonzero(np.isclose(r, v, rtol=0, atol=1e-7)).item() for v in wanted]
    fields = np.array([forces(r[:end], sigma[:end], e)[indices] for end, e in product((n,n-2),(.25,.5))])
    pairs = ((0,1),(2,3))
    assert common_weights(fields, pairs) is not None
    box = np.array([[.6,1.4],[.8,1.2],[.5,2.]])
    # Positive inward total forces throughout the box make the ratio test linear.
    ends = np.array(list(product(*box)))
    assert np.min(fields @ ends.T) > 0
    H = np.vstack([fields[:,i] - 10**.03 * fields[:,j] for i,j in ((0,1),(1,0),(2,3),(3,2))])
    H /= np.max(abs(H), axis=1)[:,None]
    U = np.vstack((H,np.eye(3),-np.eye(3)))
    v = np.r_[np.zeros(len(H)),box[:,1],-box[:,0]]
    vertices = []
    for ii in combinations(range(len(U)),3):
        idx = list(ii)
        if np.linalg.matrix_rank(U[idx]) != 3:
            continue
        x = np.linalg.solve(U[idx],v[idx])
        if np.all(U@x <= v+1e-10):
            vertices.append(x)
    vertices = np.unique(np.round(vertices,12),axis=0)
    assert len(vertices) >= 4
    columns = ["star","atom","mol","star_over_atom","mol_over_atom"]
    def values(w):
        return np.column_stack((w,w[:,0]/w[:,1],w[:,2]/w[:,1]))
    ranges = []
    for k,name in enumerate(columns):
        x = values(vertices)[:,k]
        for label,i in (("min",x.argmin()),("max",x.argmax())):
            w = vertices[i]
            # Independent LP check at each optimum, including the ratios.
            direction = np.eye(3)[k if k < 3 else (0 if k == 3 else 2)].copy()
            if k >= 3:
                direction[1] -= x[i]
            if label == "max":
                direction *= -1
            check = linprog(direction,A_ub=H,b_ub=np.zeros(len(H)),bounds=box,method="highs")
            assert check.success and np.isclose(check.fun, direction@w, rtol=0, atol=1e-8)
            ranges.append(dict(quantity=name,limit=label,value=x[i],star=w[0],atom=w[1],mol=w[2]))
    write_csv(output/"limits.csv", ranges)
    response=[]
    for k,(end,e) in enumerate(product((n,n-2),(.25,.5))):
        for j,R in enumerate(wanted):
            a,b,c=fields[k,j]
            response.append(dict(edge_kpc=.5*end,softening_kpc=e,r_kpc=R,star=a,atom=b,mol=c))
    write_csv(output/"fields.csv", response)


if __name__ == "__main__":
    limits(Path(sys.argv[1]), Path(sys.argv[2]))
