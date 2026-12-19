import sys, math, concurrent.futures as cf
from pathlib import Path
import numpy as np
sys.path.insert(0, '/home/kjhan/BACKUP/lagRamses-MACRO/tests/sidm')
import run_homogeneous_relaxation_v2 as v2
import run_macro_drift as md
out = Path(sys.argv[1]); out.mkdir(parents=True)
exe = v2.compile_driver(out, 'gfortran')
C = 8 / (3 * math.sqrt(math.pi))
base = dict(n=131072, level=3, dt=0.004, U=0.3, v0=1000.0, macro=0, angular='isotropic')
cases = [dict(base, label='constant', type='constant', sigma=1.0, end=1.0, nout=50, ref=C),
         dict(base, label='maxwell', type='power_law', sigma=1.0, end=3.0, nout=75, ref=0.5)]
with cf.ProcessPoolExecutor(30) as pool:
    for c in cases:
        rows = np.stack(list(pool.map(md.run, [(exe, c, s) for s in range(1, 65)])))
        np.save(out / f"{c['label']}.npy", rows)
        t = rows[0, :, 1]; L = np.log(rows[:, :, 12].mean(0))
        g = -np.polyfit(t, L, 1)[0]
        bs = np.random.default_rng(3)
        ge = np.std([-np.polyfit(t, np.log(rows[bs.integers(0, 64, 64), :, 12].mean(0)), 1)[0] for _ in range(300)], ddof=1)
        print(f"{c['label']}: Gamma_fit={g:.4f}+-{ge:.4f} ref(first-order)={c['ref']:.4f} ratio={g/c['ref']:.4f}")
        T = t[-1]
        for a, b in [(0, 0.2 * T), (0.2 * T, 0.5 * T), (0.5 * T, T)]:
            m = (t >= a - 1e-9) & (t <= b + 1e-9)
            print(f"   window [{a:.2f},{b:.2f}] Gamma/ref={-np.polyfit(t[m], L[m], 1)[0]/c['ref']:.4f}")
