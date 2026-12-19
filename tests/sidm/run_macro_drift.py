#!/usr/bin/env python3
"""[MACRO] Two-stream drift-decay test of the production sub_sidm_scatter.

Two equal streams at +-U/2 along x in a uniform periodic box (unit density and
unit 1D dispersion, v1D = 1000 km/s). Kinetic theory for equal masses and a
small drift gives d(du)/dt = -Gamma du with Gamma = 8/(3 sqrt(pi)) rho sigma_eff v1D,
where sigma_eff is the Eq. (5) transfer average of Ramos, Cohen & Lisanti
(arXiv:2512.17998), equal to sigma0 for a constant isotropic cross section.
Cases: constant sigma; per-pair Born Yukawa (yukawa_born + yukawa angular);
the Eq. (5) oct closure (sidm_macro_eff, isotropic). Manual LagEunha use only.
"""
import argparse, concurrent.futures as cf, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
import run_homogeneous_relaxation_v2 as v2  # noqa: E402

C = 8.0 / (3.0 * math.sqrt(math.pi))
SEFF_RATIO = 0.04225667537747  # sigma_eff/sigma0 at v1D = v0 (scipy, Eq. 5)


def argv(exe, c, seed):
    return [str(exe), str(c['n']), str(c['level']), str(c['dt']), str(c['end']), str(seed),
            c['angular'], '0.01', str(c['sigma']), '0', '0', '0', '0.8', '1', 'drift',
            str(c['U']), '1', str(c['nout']), c['type'], str(c['macro']), str(c['v0'])]


def run(job):
    exe, c, seed = job
    import subprocess
    r = subprocess.run(argv(exe, c, seed), text=True, capture_output=True, timeout=3600)
    if r.returncode != 0:
        raise RuntimeError(f"{c['label']} seed {seed}: {r.stderr[-400:]}")
    return np.loadtxt([l for l in r.stdout.splitlines() if not l.startswith('#')], ndmin=2)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seeds', type=int, default=8)
    p.add_argument('--workers', type=int, default=16)
    p.add_argument('--dt', type=float, default=0.004)
    a = p.parse_args()
    a.output.mkdir(parents=True)
    exe = v2.compile_driver(a.output, 'gfortran')
    s0 = 1.0 / SEFF_RATIO
    base = dict(n=131072, level=3, dt=a.dt, end=1.0, U=0.3, nout=10, v0=1000.0)
    cases = [dict(base, label='constant', type='constant', angular='isotropic', sigma=1.0, macro=0, seff=1.0),
             dict(base, label='born_pairs', type='yukawa_born', angular='yukawa', sigma=s0, macro=0, seff=1.0),
             dict(base, label='macro_eff', type='yukawa_born', angular='isotropic', sigma=s0, macro=1, seff=1.0)]
    # Finite-drift reference: the linear rate C*sigma_eff*v1D times the ratio of the exact
    # initial rate <sigma_T(g)|g|g_x> at drift U to its constant-sigma value (common samples).
    rng = np.random.default_rng(12345)
    g = rng.normal(0.0, math.sqrt(2.0), (8_000_000, 3)); g[:, 0] += base['U']
    gm = np.linalg.norm(g, axis=1); w = gm * g[:, 0]

    def s_t(v):  # Born transfer / sigma0, v in units of v0 (= v1D here)
        x = v * v
        return np.where(x < 1e-3, 1 - 4 * x / 3 + 1.5 * x * x,
                        2 / np.maximum(x, 1e-300) ** 2 * (np.log1p(x) - x / (1 + x)))
    x = np.linspace(0.0, 14.0, 14001)
    def seff(v1d):
        return np.trapezoid(x ** 5 * np.exp(-x * x / 2) * s_t(math.sqrt(2) * v1d * x), x) / 8.0
    f = {'constant': 1.0,
         'born_pairs': np.mean(s0 * s_t(gm) * w) / np.mean(w),
         'macro_eff': s0 * seff(math.sqrt(1.0 + base['U'] ** 2 / 12.0))}
    ok = True
    boot = np.random.default_rng(7)
    g_const = None
    with cf.ProcessPoolExecutor(a.workers) as pool, (a.output / 'summary.txt').open('w') as out:
        for c in cases:
            rows = np.stack(list(pool.map(run, [(exe, c, s) for s in range(1, a.seeds + 1)])))
            t, du_all = rows[0, :, 1], rows[:, :, 12]
            fit = lambda d: -np.polyfit(t, np.log(d.mean(axis=0)), 1)[0]
            g_fit = fit(du_all)
            g_err = np.std([fit(du_all[boot.integers(0, a.seeds, a.seeds)]) for _ in range(300)], ddof=1)
            g_ref = C * f[c['label']]
            nsig = (g_fit - g_ref) / g_err
            line = (f"{c['label']:11s} Gamma_fit={g_fit:.4f}+-{g_err:.4f} Gamma_ref(U={base['U']})={g_ref:.4f} "
                    f"(linear {C:.4f}) ratio={g_fit / g_ref:.4f} dev={nsig:+.2f} sigma "
                    f"E/E0_end={rows[:, -1, 3].mean():.6f}")
            print(line); out.write(line + '\n')
            # Pass: constant within 3% of kinetic theory; the other cases within 3% of their
            # reference after dividing out the constant-case ratio (common systematics).
            if g_const is None:
                g_const = g_fit / g_ref
                ok &= abs(g_const - 1.0) < 0.03
            else:
                rel = g_fit / g_ref / g_const
                print(f'   relative to constant: {rel:.4f}'); out.write(f'   relative to constant: {rel:.4f}\n')
                ok &= abs(rel - 1.0) < 0.03
    print('drift decay: PASS' if ok else 'drift decay: FAIL')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
