#!/usr/bin/env python3
"""[SIDM] Cell-subcycling equivalence test (Paper I-H follow-up), LagEunha only.

sidm_type='constant', isotropic, rho=1, multiplier 10. Each leaf level compares
a small-dt reference without subcycling to large-dt runs with
sidm_cell_subcycle, and to no-subcycle runs at the same large dt. Production
stops when a sampled pair probability exceeds 1; such a run is recorded as
'aborted', which is the expected outcome of the dt=0.02 no-subcycle control.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import json
import math
from pathlib import Path
import socket
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import run_homogeneous_relaxation_v2 as base  # noqa: E402

FILES = base.FILES[:-1] + [Path(base.__file__).resolve(), Path(__file__).resolve()]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--workers', type=int, default=8)
    p.add_argument('--seeds', type=int, default=256)
    args = p.parse_args()
    if socket.gethostname().split('.')[0].lower() != 'lageunha':
        p.error('run manually on LagEunha')
    args.output.mkdir(parents=True, exist_ok=False)
    root = base.ROOT
    hashes = {str(f.relative_to(root)): hashlib.sha256(f.read_bytes()).hexdigest() for f in FILES}
    exe = base.compile_driver(args.output, 'gfortran')
    results = []
    started = time.monotonic()
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        for level in (2, 3):
            common = dict(n=8192, level=level, end=0.2, angular='isotropic', epsilon=0.01, multiplier=10.0,
                          fdiss=0.0, shift=0.0, v2=True, sidm_type='constant', courant=0.8, nout=10)
            variants = [('ref_dt0.0005', 0.0005, 0), ('sub_dt0.02', 0.02, 1), ('sub_dt0.005', 0.005, 1),
                        ('nosub_dt0.005', 0.005, 0), ('nosub_dt0.02', 0.02, 0)]
            ref = None
            for name, dt, sub in variants:
                c = dict(common, dt=dt, cellsub=sub, label=f'const_l{level}_{name}')
                try:
                    samples, nsub_max, wall = base.run_case(pool, exe, c, range(1, args.seeds + 1), args.output)
                except RuntimeError as err:
                    results.append(dict(c, status='aborted', message=str(err)[:400]))
                    print(f"{c['label']}: aborted ({str(err)[:120]})", flush=True)
                    continue
                qm, qs = base.ens(samples, 2)
                r = dict(c, status='completed', seeds=args.seeds, time=samples[0, :, 1].tolist(),
                         q_mean=qm.tolist(), q_stderr=qs.tolist(),
                         e_max_dev=float(np.max(np.abs(samples[:, :, 3] - 1))),
                         max_energy_ledger_error=float(samples[:, :, 5].max()),
                         P_peak=float(samples[:, :, 6].max()), cell_nsub_max=nsub_max,
                         wall_cpu_seconds=wall, p_target=0.5 * min(0.1, c['courant']))
                if sub:
                    r['P_peak_within_p_target'] = bool(r['P_peak'] <= r['p_target'] * (1 + 1e-12))
                if ref is None:
                    ref = r
                else:
                    d = np.abs(qm - np.array(ref['q_mean']))
                    z = d / np.sqrt(qs ** 2 + np.array(ref['q_stderr']) ** 2 + 1e-300)
                    r.update(max_abs_diff_vs_ref=float(d.max()), max_abs_z_vs_ref=float(z[1:].max()),
                             within_0p02_of_ref=bool(d.max() <= 0.02))
                results.append(r)
                print(f"{c['label']}: Ppeak={r['P_peak']:.4g} nsub_max={nsub_max} "
                      f"diff={r.get('max_abs_diff_vs_ref', 0):.4g} z={r.get('max_abs_z_vs_ref', 0):.2f}", flush=True)
    assert hashes == {str(f.relative_to(root)): hashlib.sha256(f.read_bytes()).hexdigest() for f in FILES}
    report = dict(experiment='subcycle', scope=__doc__, host=socket.gethostname(), source_sha256=hashes,
                  git_head=subprocess.run(['git', '-C', str(root), 'rev-parse', 'HEAD'], text=True,
                                          capture_output=True).stdout.strip(),
                  results=results, wall_seconds=time.monotonic() - started)
    (args.output / 'verification.json').write_text(json.dumps(report, indent=2) + '\n')
    (args.output / 'COMPLETE').touch()
    print('completed', flush=True)


if __name__ == '__main__':
    main()
