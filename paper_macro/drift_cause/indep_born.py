"""Independent DSMC, Born Yukawa: total sigma0/(1+R^2), dsigma/dcos ∝ 1/(1+R^2(1-cos)/2)^2, R=g/v0, v0=v1D=1."""
import math, numpy as np
from concurrent.futures import ProcessPoolExecutor
N, U, dt = 400_000, 0.3, 0.004
S0 = 1 / 0.042256675377452604
C = 8 / (3 * math.sqrt(math.pi))
def run(seed):
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(N, 3)); A = np.arange(N) % 2 == 0
    v[:, 0] += np.where(A, U / 2, -U / 2); v -= v.mean(0)
    gmax_rate = S0 * 0.5            # max of S0*g/(1+g^2)
    rec, carry = [], 0.0
    for s in range(251):
        if s % 5 == 0: rec.append((v[A, 0].mean() - v[~A, 0].mean()) / U)
        if s == 250: break
        x = 0.5 * N * gmax_rate * dt + carry; nc = int(x); carry = x - nc
        idx = rng.permutation(N)[:2 * nc]; i, j = idx[:nc], idx[nc:]
        g = v[i] - v[j]; gm = np.linalg.norm(g, axis=1)
        acc = rng.random(nc) < S0 * gm / (1 + gm * gm) / gmax_rate
        i, j, g, gm = i[acc], j[acc], g[acc], gm[acc]
        a = gm * gm / 2; k = 2 * a / (1 + 2 * a)
        w = (1 / (1 - rng.random(len(i)) * k) - 1) / a        # w = 1 - cos
        ct = 1 - w; st = np.sqrt(np.clip(1 - ct * ct, 0, None)); ph = 2 * math.pi * rng.random(len(i))
        e1 = g / gm[:, None]
        t = np.where(np.abs(e1[:, :1]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
        e2 = np.cross(e1, t); e2 /= np.linalg.norm(e2, axis=1)[:, None]; e3 = np.cross(e1, e2)
        n = (ct[:, None] * e1 + (st * np.cos(ph))[:, None] * e2 + (st * np.sin(ph))[:, None] * e3) * gm[:, None]
        vcm = 0.5 * (v[i] + v[j]); v[i] = vcm + 0.5 * n; v[j] = vcm - 0.5 * n
    return np.array(rec)
if __name__ == '__main__':
    with ProcessPoolExecutor(32) as p:
        R = np.stack(list(p.map(run, range(1000, 1320))))
    t = np.linspace(0, 1, 51); L = np.log(R.mean(0)); bs = np.random.default_rng(1)
    g = -np.polyfit(t, L, 1)[0]
    ge = np.std([-np.polyfit(t, np.log(R[bs.integers(0, 320, 320)].mean(0)), 1)[0] for _ in range(300)], ddof=1)
    print(f"INDEP born: Gamma={g:.4f}+-{ge:.4f}  /linear C={g/C:.4f}  /finite-U ref 1.4869={g/1.4869:.4f}")
