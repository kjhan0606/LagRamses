"""A force test for spherical halo densities convex in squared radius.

Only the radii, error scales, baryonic fields and QUMOND predictions enter.
Monotonic shell densities allow arbitrary downward jumps. Convexity in
x=r^2 is a stronger assumption. Test it both by four edges and by all
positive mixtures of (1-x/a^2)_+. Work in kpc and km/s, with G absorbed.
"""
from itertools import combinations
from pathlib import Path
import hashlib
import json
import math

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1] / "results"
KPC = 3.0856775814913673e19


def read(name, sha):
    path = ROOT / name
    if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
        raise ValueError(name)
    return path


def root(c, d, e):
    """First nonnegative crossing of c + d*k + e*k^2, or zero if c>=0."""
    c = np.minimum(c, 0.)
    if np.any(d <= 0.) or np.any(d*d <= 4*c*e):
        raise ArithmeticError("Check the positive-speed interval")
    return -2*c/(d + np.sqrt(d*d - 4*c*e))


def support(w, q, sig, b):
    """Largest weighted sum w.(V^2-b) permitted by a common tolerance k."""
    return root(w @ (q*q-b), abs(w) @ (2*q*sig), w @ sig**2)


def shell_bound(r, q, sig, b, ids):
    """Three successive shell means must be convex at their mean x values."""
    z = np.r_[0., r]
    q, sig, b = (np.r_[0., v] for v in (q, sig, b))
    best = None
    for start in range(0, len(ids), 40000):
        ix = ids[start:start+40000]
        radii = z[ix]
        vol = np.diff(radii**3)
        x = .6*np.diff(radii**5)/vol
        f = (x[:, 1]-x[:, 0])/(x[:, 2]-x[:, 0])
        # Linear combination (1-f)*S01 - S12 + f*S23.
        p = (1-f)/vol[:, 0]
        s = 1/vol[:, 1]
        t = f/vol[:, 2]
        w = np.column_stack((-p, p+s, -s-t, t))*radii
        k = root(np.sum(w*(q[ix]**2-b[ix]), axis=1),
                 np.sum(abs(w)*2*q[ix]*sig[ix], axis=1),
                 np.sum(w*sig[ix]**2, axis=1))
        j = k.argmax()
        if best is None or best["k"] < k[j]:
            best = dict(k=float(k[j]), edges=radii[j].tolist(),
                        weights=w[j].tolist(), x=x[j].tolist(), f=float(f[j]))
    return best


def basis(r, a):
    """V_h^2 for unit 4*pi*G*rho(0)/3. Integrate density to min(r,a)."""
    u = np.minimum(r[:, None], a)
    return (u**3/r[:, None])*(1.-.6*(u/a)**2)


def continuum_min(r, w):
    """Candidate minima of w.K(a) for a>=r[0], with K the basis column.

    For a<r[0] all columns are proportional. Beyond that radius the
    first element K_1 increases from 0.4*r[0]^2. Repeated radii refer
    to two numerical targets for the same physical halo.
    """
    r, inverse = np.unique(r, return_inverse=True)
    w = np.bincount(inverse.ravel(), weights=w)
    edges = np.r_[r, np.inf]
    # w.K is A + B/a^2 + C*a^3 in each finite interval.
    B = -.6*np.cumsum(w*r**4)[:-1]
    C = .4*np.cumsum((w/r)[::-1])[::-1][1:]
    keep = (B > 0.) & (C > 0.)
    star = np.clip((2*B[keep]/(3*C[keep]))**.2, r[:-1][keep], r[1:][keep])
    a = np.r_[edges, star]
    return a, w @ basis(r, a)


def convex_fit(r, q, sig, b):
    # A constructive upper bound. Update the k^2 sigma^2 term of the
    # squared-speed intervals, then add minima of the dual as new knots.
    knots = np.unique(np.r_[r, np.linspace(r[0], r[-1], 160), 2*r[-1], 1.e5])
    if r[0] != min(r) or r[-1] != max(r):
        raise ValueError('Expected radial endpoints')
    norm = 2*q*sig
    k = 0.
    for it in range(65):
        mat = basis(r, knots)/norm[:, None]
        scale = mat.max(axis=0)
        mat /= scale
        target = (q*q-b+(sig*k)**2)/norm
        sol = linprog(np.r_[np.zeros(len(knots)), 1.],
                      A_ub=np.c_[np.vstack((mat, -mat)), -np.ones(2*len(r))],
                      b_ub=np.r_[target, -target], method="highs",
                      options=dict(primal_feasibility_tolerance=1.e-9,
                                   dual_feasibility_tolerance=1.e-10))
        if not sol.success:
            raise ArithmeticError(sol.message)
        coeff = np.maximum(0., sol.x[:-1])/scale
        v = np.sqrt(b + basis(r, knots) @ coeff)
        k = float(np.max(abs(v-q)/sig))
        # w.K(a)>=0 for every a implies w.(V^2-b)>=0 for every halo.
        u, l = np.split(-sol.ineqlin.marginals, 2)
        w = (u-l)/norm
        test, raw = continuum_min(r, w)
        correction = (max(0., -float(raw.min()))+1.e-12)/(.4*r[0]**2)
        w[0] += correction
        if continuum_min(r, w)[1].min() < 0.:
            raise ArithmeticError("Dual inequality failed")
        lower = float(support(w, q, sig, b))
        if lower > k+1.e-8:
            raise ArithmeticError("Dual exceeds upper bound")
        if k-lower < 2.e-6:
            break
        knots = np.unique(np.r_[knots, test[np.isfinite(test) & (raw < 0)]])
    active = coeff > 0.
    a, h = knots[active], coeff[active]
    # Independently integrate the truncated parabolas in each shell.
    from scipy.integrate import quad
    gm = np.array([quad(lambda x: 3*x*x*np.sum(h*np.maximum(0., 1.-(x/a)**2)),
                        0., R, points=a[a<R], limit=250)[0] for R in r])
    np.testing.assert_allclose(gm, r*(v*v-b), rtol=2.e-11)
    return dict(lower=lower, upper=k, iterations=it+1, knots_kpc=a.tolist(),
                weights=h.tolist(), speeds=v.tolist(), dual=w.tolist(),
                dual_padding=correction, distance=float(np.linalg.norm((v-q)/sig)))


def ordered_fit(r, q, sig, b):
    # Exact chord and order check for nonnegative nonincreasing density.
    z = np.r_[0., r]
    m, slope, quad = [np.r_[0., r*arr] for arr in (q*q-b, 2*q*sig, sig*sig)]
    i, j, t = np.array(list(combinations(range(len(z)), 3))).T
    f = (z[j]**3-z[i]**3)/(z[t]**3-z[i]**3)
    a, c = np.triu_indices(len(z), 1)
    ids = np.vstack((np.c_[a, c, c], np.c_[i, j, t]))
    def gap(v, side):
        return np.r_[v[c]-side*v[a], v[j]-side*((1-f)*v[i]+f*v[t])]
    k = root(gap(m, 1), gap(slope, -1), gap(quad, 1))
    limit = int(k.argmax())
    return dict(k=float(k[limit]), edges=np.unique(z[ids[limit]]).tolist())


def main():
    table = read("ngc2403_external_halo_1324385/rings.csv",
                 "5aa666ca0adbbf86e5555e28ca71de2e3830fa1421f56d7d87eddbfbb55e56ec")
    data = np.genfromtxt(table, delimiter=",", names=True,
                         usecols=("stellar_ml", "radius_kpc", "sigma_vobs", "vbar", "vqumond"))
    prev = json.loads(read("rar_paper3_1758819/paper3.json",
                           "c42a620c8352e0c2379c285f61e71536f901f920ed603c909ffcd3d836caecee").read_text())
    ids = np.array(list(combinations(range(65), 4)), dtype=np.int16)
    assert len(ids) == math.comb(65, 4)
    output = []
    for ml, sha in ((.5, "9d4377a64023ea39268797dcc5b0d5c2560685d736887a94907e7fe80d814f6f"),
                    (.7, "7d3cc64edfe7223596f4e490b631d6d24113070efd33777dda71423e967d7088")):
        fields = json.loads(read(f"ngc2403_table2_1751183/mesh_{ml}.json", sha).read_text())
        assert fields["ml"] == ml and fields["box_kpc"] == 256
        rows = data[data["stellar_ml"] == ml]
        r, sig = rows["radius_kpc"], rows["sigma_vobs"]
        assert len(r) == 64 and np.all(np.diff(r) > 0) and min(sig) > 0
        assert [grid["mesh"] for grid in fields["grids"]] == [2048, 4096]
        for grid in fields["grids"]:
            np.testing.assert_array_equal(r, grid["spherical_radii_kpc"])
            pc = 1000*grid["cell_kpc"]
            assert grid["mesh"]*pc == 256000.
            b = np.asarray(grid["newtonian_midplane_m_s2"])*r*KPC/1.e6
            q = np.sqrt(np.asarray(grid["qumond_midplane_m_s2"])*r*KPC/1.e6)
            assert np.all(q*q > b) and np.all(b > 0.)
            ordered = ordered_fit(r, q, sig, b)
            four = shell_bound(r, q, sig, b, ids)
            fit = convex_fit(r, q, sig, b)
            assert max(ordered["k"], four["k"], fit["lower"]) <= fit["upper"]+1.e-8
            assert min(q/sig) > fit["upper"]
            if pc == 125.:
                for v, label in ((q, "vqumond"), (np.sqrt(b), "vbar")):
                    np.testing.assert_allclose(v, rows[label], rtol=0., atol=1.e-6)
                ref, = (p for p in prev if p["ml"] == ml and p["target"] == "qumond")
                np.testing.assert_allclose(ordered["k"], ref["k"], atol=2.e-6)
                assert ordered["edges"] == ref["witness_kpc"]
                saved = fit, four
            # Carry the original four edges and the original physical halo
            # to the finer grid. No scale or amplitude is adjusted.
            old, old_edges = saved
            edges = np.searchsorted(np.r_[0., r], old_edges["edges"])
            frozen_k = shell_bound(r, q, sig, b, edges[None, :])["k"]
            frozen_v = np.sqrt(b + basis(r, np.array(old["knots_kpc"])) @ old["weights"])
            transfer = float(np.max(abs(frozen_v-q)/sig))
            print(ml, pc, "ordered", ordered, "convex", fit["lower"], fit["upper"],
                  "iterations", fit["iterations"], "four", four["k"], four["edges"],
                  "old edges", frozen_k, "old halo", transfer, flush=True)
            assert transfer + 1.e-8 >= fit["lower"]
            output.append(dict(ml=ml, cell_pc=pc, ordered=ordered, convex=fit,
                               four=four, fixed_edges_k=frozen_k, fixed_halo_k=transfer,
                               radii=r.tolist(), sig=sig.tolist(), b=b.tolist(), q=q.tolist()))
    Path("bounds.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
