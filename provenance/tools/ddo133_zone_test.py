"""Test boundary sensitivity and bound the residual with free inner and outer tides."""
import sys
from pathlib import Path

import numpy as np
from ddo133_quadrupole import A, KPC, VIEWS, modes, basis, solve, read, write_csv, fit, CAP


def free_fit(B, target, tides, cap):
    # Eliminate two unrestricted complex moments by orthogonal projection.
    b = target.ravel()
    M = B.reshape(b.size, -1)
    Q, _ = np.linalg.qr(tides)
    P = M-Q@(Q.conj().T@M)
    y = b-Q@(Q.conj().T@b)
    # Normalize columns to prevent low-density shells from slowing convergence.
    weights = np.linalg.norm(P, axis=0)
    assert min(weights) > 0
    P = P/weights
    radii = cap*weights
    H = P.conj().T@P
    h = P.conj().T@y
    L = np.linalg.eigvalsh(H)[-1]
    scale = np.linalg.norm(b)
    x = z = np.zeros(M.shape[1], complex)
    for i in range(30000):
        u = z-(H@z-h)/L
        new = u/np.maximum(1, abs(u)/radii)
        z, x = new+i/(i+3)*(new-x), new
        if i % 50 == 0:
            d = y-P@x
            norm = np.linalg.norm(d)
            # Support function of the product of complex discs.
            w = d/norm
            lower = (np.vdot(w,y).real-radii@abs(P.conj().T@w))/scale
            upper = norm/scale
            if upper-lower < 1.e-6:
                break
    x = x/weights
    print("certificate", cap, i, lower, upper, max(abs(x)), flush=True)
    assert -1e-12 <= upper-lower < 1.e-6 and max(abs(x)) <= cap+1e-12
    np.testing.assert_allclose(tides.conj().T@w, 0., atol=1.e-9)
    tide = np.linalg.lstsq(tides, b-M@x, rcond=None)[0]
    np.testing.assert_allclose(np.linalg.norm(b-M@x-tides@tide)/scale, upper)
    return lower, upper, x, tide, w


def main(base, out):
    out.mkdir()
    prior = read(base/"ddo133_force_sampling_1754903/products/level12.csv")
    r = A*KPC
    # Interior multipole potential proportional to -R^-3, exterior to -R^2.
    tides = np.column_stack([np.r_[-3/r**4, 2j/r**4], np.r_[2*r, 2j*r]])
    tests, bounds, certs = [], [], {}
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as src:
        np.testing.assert_array_equal(src["angles"], VIEWS)
        for k, (gp, qp) in enumerate(src["planes"]):
            g, N = modes(gp)
            q, F = modes(qp)
            e, _, den = solve(r, g*r, np.sqrt(q*r), False)
            assert e == 0 and den.min() > 0
            target = F[2]-N[2]
            B = basis(r, den, len(r)-1)
            old = [row for row in prior if int(row["view"]) == k]
            np.testing.assert_array_equal(A, [float(row["arcsec"]) for row in old])
            rms = np.array([np.hypot(float(row["radial_rms"]), float(row["tangential_rms"])) for row in old])
            for edge in range(120, 157):
                parts = np.split(B, np.array([101,edge,174])-64, axis=-1)
                mat = np.stack([p.sum(axis=-1) for p in parts], axis=-1)
                d = target-mat@fit(mat,target)
                ratio = rms/np.linalg.norm(d, axis=0)
                if edge == 138:
                    np.testing.assert_allclose(ratio, [float(row["noise_over_gap"]) for row in old], rtol=1e-8)
                tests.append(dict(view=k,edge=edge,peak_arcsec=A[ratio.argmax()],
                                  peak_ratio=ratio.max(),at138=ratio[A==138].item(),
                                  relative_gap=np.linalg.norm(d)/np.linalg.norm(target)))
            for cap in (CAP, 1.):
                lo, hi, x, t, w = free_fit(B, target, tides, cap)
                assert hi <= min(row["relative_gap"] for row in tests if row["view"] == k)+1e-6
                bounds.append(dict(view=k,cap=cap,lower=lo,upper=hi,active=sum(abs(x)>cap-1e-6)))
                certs[f"v{k}_cap{int(100*cap)}"] = np.r_[x,t,w]
    write_csv(out/"edges.csv", tests)
    write_csv(out/"bounds.csv", bounds)
    np.savez_compressed(out/"witness.npz", **certs)
    for edge in (120,129,138,147,156):
        rows = [s for s in tests if s["edge"] == edge]
        print(edge, [int(s["peak_arcsec"]) for s in rows])
    for key in ("peak_ratio","at138","relative_gap"):
        vals = [s[key] for s in tests]
        print(key,min(vals),max(vals))
    print("coincident",sum(s["peak_arcsec"]==s["edge"] for s in tests),
          "over_third", sum(s["peak_ratio"]>1/3 for s in tests))


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
