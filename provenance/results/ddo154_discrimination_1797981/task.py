"""Bound the separation of two finite sets of predictions by one linear contrast."""
from contextlib import redirect_stdout
import csv
import json
import os
from pathlib import Path
import runpy

import numpy as np
from scipy.optimize import linprog, minimize

# Recompute the parent inputs. The batch script checks all three reports byte for byte.
root = Path.cwd()
(root/"replay").mkdir()
os.chdir("replay")
for name in ("halo.json", "ring_fields.json", "iorio.txt"):
    Path(name).symlink_to(root/name)
with open("summary.json", "x") as stream, redirect_stdout(stream):
    p = runpy.run_path(str(root/"parent.py"))
os.chdir(root)
A, dark, data = (p[k] for k in ("A", "dark", "measurements"))
r, angles = p["r"], p["angles"]
span = p["span"]
Q = np.array([q for b, q in A.values()])
N = np.array([[b+d for d in dark.values()] for b, q in A.values()])
paired = (Q[:, None, :]-N).reshape(-1, 12)
free = (Q[:, None, None, :]-N[None, :, :, :]).reshape(-1, 12)
assert paired.shape == (144, 12) and free.shape == (1152, 12)


def bound(D):
    # A feasible unit direction bounds the optimum below. Any convex combination
    # of model differences bounds it above by its norm. The origin means no gap.
    dim = D.shape[1]
    def mixture(rows, target):
        m = len(rows)
        return linprog(np.zeros(m), A_eq=np.vstack((rows.T, np.ones(m))),
                       b_eq=np.r_[target, 1.], bounds=(0, None), method="highs",
                       options={"primal_feasibility_tolerance": 1e-9})

    zero = mixture(D, np.zeros(dim))
    if zero.success:
        upper = np.linalg.norm(np.maximum(zero.x, 0) @ D)/np.maximum(zero.x, 0).sum()
        assert upper < 1e-7
        return np.zeros(dim), 0., upper
    assert zero.status == 2
    # Minimize the length needed for a gap of one. Use the actual achieved
    # minimum projection, independent of optimizer status.
    sol = minimize(lambda x: .5*x@x, np.zeros(dim), jac=lambda x: x, method="SLSQP",
                   constraints=[dict(type="ineq", fun=lambda x: D@x-1, jac=lambda x: D)],
                   options={"ftol": 1e-12, "maxiter": 500})
    u = sol.x/np.linalg.norm(sol.x)
    low = np.min(D@u)
    assert low > 0
    # Minimize the L-infinity distance to the proposed supporting point.
    m = len(D)
    K = np.vstack((D.T, -D.T))
    up = linprog(np.r_[np.zeros(m), 1.], A_ub=np.column_stack((K, -np.ones(2*dim))),
                 b_ub=np.r_[u, -u]*low, A_eq=np.r_[np.ones(m), 0.][None, :],
                 b_eq=[1.], bounds=(0, None), method="highs")
    assert up.success
    weights = np.maximum(up.x[:-1], 0)
    high = np.linalg.norm(weights@D)/weights.sum()
    assert low-1e-10 <= high <= low+1e-6, (low, high)
    return u, low, max(low, high)


# Two elementary controls with known optimum.
np.testing.assert_allclose(bound(np.array([[1., 0], [0, 1.]]))[1:], 2**-.5)
assert bound(np.array([[1., 0], [-1., 0]]))[1] == 0
result, rows = {}, []
for corr in ("diagonal", "exponential_1kpc"):
    obs, full, _ = data["circular", corr, "all_triplets"]
    cubic = data["circular", corr, "above_cubic"][1]
    # Orthogonal decomposition in whitened coordinates. A direct polynomial
    # regression of the triplets must remove exactly the same two modes.
    smooth, _ = np.linalg.qr(full @ np.column_stack((r**2, r**3)))
    total = np.linalg.norm(paired @ full.T, axis=1)**2
    broad = np.linalg.norm(paired @ full.T @ smooth, axis=1)**2
    fine = np.linalg.norm(paired @ cubic.T, axis=1)**2
    np.testing.assert_allclose(total, broad+fine, rtol=1e-10)
    idx = np.repeat([key[1] == (64, 1024) for key in A], 18)
    out = dict(fraction_smooth=span(broad/total), fraction_smooth_62pc=span((broad/total)[idx]))
    for design in p["designs"]:
        T = data["circular", corr, design][1]
        out[design] = {}
        for mode, delta in (("shared", paired), ("independent", free)):
            unit, low, high = bound(delta @ T.T)
            w = unit@T
            entry = dict(lower=low, upper=high)
            if low > 0:
                np.testing.assert_allclose(np.min(delta@w), low, atol=1e-9)
                entry.update(q=span(Q@w), nfw=span(N@w), observed=obs@w,
                             rotation_fixed=data["rotation_fixed", corr, design][0]@w)
                if mode == "independent":
                    np.testing.assert_allclose(np.min(Q@w)-np.max(N@w), low, atol=1e-9)
                for a, x in zip(angles, w, strict=True):
                    rows.append([corr, design, mode, a, x])
            out[design][mode] = entry
    result[corr] = out
with open("weights.csv", "x", newline="") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["correlation", "design", "mode", "arcsec", "weight_per_1e12th_m_s2"])
    writer.writerows(rows)
print(json.dumps(result, allow_nan=False, indent=2))
