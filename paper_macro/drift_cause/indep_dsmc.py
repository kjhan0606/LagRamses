"""Independent homogeneous DSMC (Bird NTC, one global cell, disjoint candidate pairs).
Not lagRamses code. Two streams +-U/2 along x, unit 1D dispersion, rho=1."""
import math, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
N, U, dt = 400_000, 0.3, 0.004
C = 8 / (3 * math.sqrt(math.pi))
def run(arg):
    law, seed, T, nout = arg
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(N, 3)); A = np.arange(N) % 2 == 0
    v[:, 0] += np.where(A, U / 2, -U / 2); v -= v.mean(0)
    gmax = 9.0 if law == 'constant' else None
    nstep = int(round(T / dt)); every = nstep // nout; rec = []
    carry = 0.0
    for s in range(nstep + 1):
        if s % every == 0:
            rec.append((v[A, 0].mean() - v[~A, 0].mean()) / U)
        if s == nstep: break
        rate = gmax if law == 'constant' else 1.0   # sigma*g majorant (sigma0=v0=1)
        x = 0.5 * N * rate * dt + carry; nc = int(x); carry = x - nc
        idx = rng.permutation(N)[:2 * nc]; i, j = idx[:nc], idx[nc:]
        g = v[i] - v[j]; gm = np.linalg.norm(g, axis=1)
        acc = rng.random(nc) < (gm / gmax if law == 'constant' else 1.0)
        assert law != 'constant' or gm.max() < gmax
        i, j, gm = i[acc], j[acc], gm[acc]
        ct = 2 * rng.random(len(i)) - 1; ph = 2 * math.pi * rng.random(len(i)); st = np.sqrt(1 - ct * ct)
        n = np.stack([st * np.cos(ph), st * np.sin(ph), ct], 1) * gm[:, None]
        vcm = 0.5 * (v[i] + v[j]); v[i] = vcm + 0.5 * n; v[j] = vcm - 0.5 * n
    return np.array(rec)
if __name__ == '__main__':
    for law, T, nout, ref in [('constant', 1.0, 50, C), ('maxwell', 3.0, 75, 0.5)]:
        with ProcessPoolExecutor(16) as p:
            R = np.stack(list(p.map(run, [(law, 100 + k, T, nout) for k in range(16)])))
        t = np.linspace(0, T, nout + 1); L = np.log(R.mean(0))
        bs = np.random.default_rng(1)
        g = -np.polyfit(t, L, 1)[0]
        ge = np.std([-np.polyfit(t, np.log(R[bs.integers(0, 16, 16)].mean(0)), 1)[0] for _ in range(300)], ddof=1)
        print(f"INDEP {law}: Gamma/ref={g/ref:.4f}+-{ge/ref:.4f}")
        for a, b in [(0, 0.2 * T), (0.2 * T, 0.5 * T), (0.5 * T, T)]:
            m = (t >= a - 1e-9) & (t <= b + 1e-9)
            print(f"   window [{a:.2f},{b:.2f}] Gamma/ref={-np.polyfit(t[m], L[m], 1)[0]/ref:.4f}")
