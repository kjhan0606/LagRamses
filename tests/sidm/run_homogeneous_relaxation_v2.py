#!/usr/bin/env python3
"""[SIDM] Paper I-H follow-up experiments on the main (deda2879b) sub_sidm_scatter.

Manual LagEunha execution only, like run_homogeneous_relaxation.py. The
complete production routine is extracted unchanged and linked to
homogeneous_relaxation_v2.f90. Experiments:

replay    17-condition, 256-stream matrix of Paper I-H. Each trajectory is
          compared byte-for-byte with the archived output of job 1270926 and
          summarised with the archived analytic reference.
ranks     Emulated rank decomposition: contiguous grid blocks, one persistent
          production stream per rank, advanced after every call as in
          sidm_scatter. Compared with the analytic Q(t).
subcycle  sidm_type='constant' (the only cross section the cell subcycling
          accepts). Large dt with cell subcycling and without it, against a
          small-dt, no-subcycle reference. Also checks the sampled per-pair
          P never exceeds p_target=0.5*min(0.1,sidm_courant).
shear     Transverse shear mode u_y=U sin(2 pi m x) with Maxwell molecules
          (sigma*v constant). The stress relaxation rate is nu=A/2 (rho=1),
          the Chapman-Enskog viscosity eta=p/nu, and the hydrodynamic decay
          rate Gamma=k^2 sigma_v^2/nu. The leaf-cell scan measures the
          cell-confinement bias as a function of dx/lambda_mfp and N_cell.
No RAMSES AMR tree, MPI, gravity or halo is tested here.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import json
import math
import os
from pathlib import Path
import socket
import subprocess
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).parent))
import run_homogeneous_relaxation as v1  # noqa: E402

DRIVER = Path(__file__).with_name('homogeneous_relaxation_v2.f90')
FILES = [ROOT / 'patch/cuRamses/sidm_scatter.f90',
         ROOT / 'patch/cuRamses/sidm_estimator.f90',
         ROOT / 'patch/cuRamses/sidm_angular.f90', ROOT / 'amr/random.f90',
         DRIVER, Path(__file__).resolve()]
ARCHIVE = ROOT / 'paper/data/homogeneous_relaxation_matrix_256_20261105_v1/results_1270926/experiment'


def compile_driver(output, compiler):
    build = output / 'build'
    build.mkdir()
    snapshots = output / 'sources'
    snapshots.mkdir()
    for path in FILES:
        (snapshots / path.name).write_bytes(path.read_bytes())
    source = (snapshots / 'sidm_scatter.f90').read_text()
    start, end = '\nsubroutine sub_sidm_scatter(', 'end subroutine sub_sidm_scatter'
    if source.count(start) != 1 or source.count(end) != 1:
        raise ValueError('ambiguous production routine boundaries')
    routine = 'subroutine sub_sidm_scatter(' + source.split(start)[1].split(end)[0] + end + '\n'
    (build / 'production_sub_sidm_scatter.f90').write_text(routine)
    environment, program = (snapshots / DRIVER.name).read_text().split('program homogeneous_relaxation\n')
    (build / 'environment.f90').write_text(environment)
    (build / 'driver.f90').write_text('program homogeneous_relaxation\n' + program)
    flags = ['-O2', '-fcheck=bounds', '-fbacktrace', '-ffree-line-length-none', '-cpp', '-DWITHOUTMPI']
    commands = [[compiler, *flags, '-c', 'environment.f90'],
                [compiler, *flags, str(snapshots / 'random.f90'), str(snapshots / 'sidm_estimator.f90'),
                 str(snapshots / 'sidm_angular.f90'), 'production_sub_sidm_scatter.f90', 'driver.f90',
                 'environment.o', '-o', 'relaxation']]
    with (output / 'build.log').open('w') as log:
        for command in commands:
            log.write(repr(command) + '\n'); log.flush()
            subprocess.run(command, cwd=build, stdout=log, stderr=subprocess.STDOUT, check=True)
    return build / 'relaxation'


def argv(exe, c, seed):
    base = [str(exe), str(c['n']), str(c['level']), str(c['dt']), str(c['end']), str(seed),
            c['angular'], str(c['epsilon']), str(c['multiplier']), str(c['fdiss']), str(c['shift'])]
    if c.get('v2'):
        base += [str(int(c.get('cellsub', 0))), str(c.get('courant', 0.8)), str(c.get('nranks', 1)),
                 c.get('init', 'quad'), str(c.get('amplitude', 0.0)), str(c.get('mode', 1)),
                 str(c.get('nout', 10)), c.get('sidm_type', 'power_law')]
    return base


def run_one(job):
    exe, c, seed, out = job
    t0 = time.monotonic()
    r = subprocess.run(argv(exe, c, seed), text=True, capture_output=True, timeout=c.get('timeout', 600))
    Path(out).write_text(r.stdout + r.stderr)
    if r.returncode != 0:
        raise RuntimeError(f"{c['label']} seed {seed}: exit {r.returncode}: {r.stderr[-400:]}")
    rows = np.loadtxt([l for l in r.stdout.splitlines() if not l.startswith('#')], ndmin=2)
    nsub = [l for l in r.stderr.splitlines() if l.startswith('# cell_nsub_max=')]
    nsub_max = int(nsub[0].split('=')[1].split()[0]) if nsub else 0
    return rows, nsub_max, time.monotonic() - t0


def run_case(pool, exe, c, seeds, outdir):
    jobs = [(exe, c, s, str(outdir / f"{c['label']}_seed{s - 1}.txt")) for s in seeds]
    res = list(pool.map(run_one, jobs))
    return np.stack([r[0] for r in res]), max(r[1] for r in res), sum(r[2] for r in res)


def ens(samples, col):
    x = samples[:, :, col]
    return x.mean(axis=0), x.std(axis=0, ddof=1) / math.sqrt(x.shape[0])


def exp_replay(pool, exe, out, args):
    results, mismatched = [], []
    for c in v1.cases():
        samples, _, wall = run_case(pool, exe, c, range(1, args.seeds + 1), out)
        for s in range(args.seeds):
            mine = [l for l in (out / f"{c['label']}_seed{s}.txt").read_text().splitlines() if not l.startswith('#')]
            ref = [l for l in (ARCHIVE / f"{c['label']}_seed{s}.txt").read_text().splitlines() if not l.startswith('#')]
            if mine != ref:
                mismatched.append(f"{c['label']}_seed{s}")
        r = v1.summarize(c, list(samples)); r['wall_cpu_seconds'] = wall
        results.append(r)
        print(f"replay {c['label']}: err={r['max_q_error_relative_to_initial']:.4g} mismatched_so_far={len(mismatched)}", flush=True)
    return dict(results=results, trajectories=len(results) * args.seeds,
                bitwise_mismatched=mismatched, bitwise_identical=not mismatched,
                all_cases_within_accuracy_target=all(r['within_2percent_initial_stress'] for r in results))


def exp_ranks(pool, exe, out, args):
    results = []
    for label, nranks in (('iso_l3_dt0.01', 8), ('ruth_eps0.01_total', 8), ('iso_lowN', 8)):
        base = next(c for c in v1.cases() if c['label'] == label)
        for nr in (1, nranks):
            c = dict(base, v2=True, nranks=nr, label=f'{label}_ranks{nr}')
            reps = 256 // nranks
            samples, _, wall = run_case(pool, exe, c, range(1, reps + 1), out)
            r = v1.summarize(c, list(samples)); r['wall_cpu_seconds'] = wall; r['nranks'] = nr
            z = (np.abs(np.array(r['q_mean']) - np.array(r['q_reference']))
                 / np.maximum(np.array(r['q_stderr']), 1e-300))
            r['max_abs_z'] = float(z[1:].max())
            results.append(r)
            print(f"ranks {c['label']}: err={r['max_q_error_relative_to_initial']:.4g} maxz={r['max_abs_z']:.2f}", flush=True)
    return dict(results=results,
                all_cases_within_accuracy_target=all(r['within_2percent_initial_stress'] for r in results))


def exp_subcycle(pool, exe, out, args):
    results = []
    for level in (2, 3):
        base = dict(n=8192, level=level, end=0.2, angular='isotropic', epsilon=0.01, multiplier=10.0,
                    fdiss=0.0, shift=0.0, v2=True, sidm_type='constant', courant=0.8, nout=10)
        variants = [('ref_dt0.0005', dict(dt=0.0005, cellsub=0)),
                    ('sub_dt0.02', dict(dt=0.02, cellsub=1)),
                    ('sub_dt0.005', dict(dt=0.005, cellsub=1)),
                    ('nosub_dt0.02', dict(dt=0.02, cellsub=0))]
        ref = None
        for name, v in variants:
            c = dict(base, **v, label=f'const_l{level}_{name}')
            samples, nsub_max, wall = run_case(pool, exe, c, range(1, args.seeds + 1), out)
            qm, qs = ens(samples, 2); em, _ = ens(samples, 3)
            r = dict(c, seeds=args.seeds, time=samples[0, :, 1].tolist(), q_mean=qm.tolist(), q_stderr=qs.tolist(),
                     e_max_dev=float(np.max(np.abs(samples[:, :, 3] - 1))),
                     max_energy_ledger_error=float(samples[:, :, 5].max()),
                     P_peak=float(samples[:, :, 6].max()), cell_nsub_max=nsub_max, wall_cpu_seconds=wall,
                     p_target=0.5 * min(0.1, c['courant']))
            r['P_peak_within_p_target'] = bool(r['P_peak'] <= r['p_target'] * (1 + 1e-12)) if v['cellsub'] else None
            if ref is None:
                ref = r
            else:
                d = np.abs(qm - np.array(ref['q_mean']))
                z = d / np.sqrt(qs ** 2 + np.array(ref['q_stderr']) ** 2 + 1e-300)
                r.update(max_abs_diff_vs_ref=float(d.max()), max_abs_z_vs_ref=float(z[1:].max()),
                         within_0p02_of_ref=bool(d.max() <= 0.02))
            results.append(r)
            print(f"subcycle {c['label']}: Ppeak={r['P_peak']:.4g} nsub_max={nsub_max} "
                  f"diff={r.get('max_abs_diff_vs_ref', 0):.4g} z={r.get('max_abs_z_vs_ref', 0):.2f}", flush=True)
    return dict(results=results)


def shear_reference(A, m, sigma2=1.0):
    nu = A / 2
    k = 2 * math.pi * m
    gamma_ce = k * k * sigma2 / nu
    disc = nu * nu - 4 * k * k * sigma2
    gamma_mc = (nu - math.sqrt(disc)) / 2 if disc > 0 else float('nan')
    return dict(nu=nu, k=k, lambda_mfp=math.sqrt(sigma2) / nu, Kn=k * math.sqrt(sigma2) / nu,
                gamma_chapman_enskog=gamma_ce, gamma_maxwell_cattaneo=gamma_mc)


def exp_shear(pool, exe, out, args):
    A, m, U = 40 * math.pi, 1, 0.1
    ref = shear_reference(A, m)
    grid = [(2 ** 20, lv) for lv in (3, 4, 5, 6, 7)] + [(2 ** 22, lv) for lv in (6, 7)]
    if args.shear_quick:
        grid = [(2 ** 20, 5)]
    results = []
    for n, level in grid:
        c = dict(n=n, level=level, dt=args.shear_dt, end=args.shear_end, angular='isotropic', epsilon=0.01,
                 multiplier=A, fdiss=0.0, shift=0.0, v2=True, init='shear', amplitude=U, mode=m,
                 nout=args.shear_nout, sidm_type='power_law', timeout=args.shear_timeout,
                 label=f'shear_n{n}_l{level}')
        samples, _, wall = run_case(pool, exe, c, range(1, args.shear_seeds + 1), out)
        t = samples[0, :, 1]; amp = samples[:, :, 12]
        mean = amp.mean(axis=0); se = amp.std(axis=0, ddof=1) / math.sqrt(amp.shape[0])
        # Fit ln(mean amplitude) after the initial kinetic transient (t >= 2/nu).
        sel = (t >= 2 / ref['nu']) & (mean > 0.05)
        w = (mean[sel] / se[sel]) ** 2
        slope, icpt = np.polyfit(t[sel], np.log(mean[sel]), 1, w=np.sqrt(w))
        per_seed = [np.polyfit(t[sel], np.log(np.clip(a[sel], 1e-6, None)), 1)[0] for a in amp]
        g = -slope; g_se = float(np.std(per_seed, ddof=1) / math.sqrt(len(per_seed)))
        dx = 0.5 ** level
        r = dict(c, seeds=args.shear_seeds, time=t.tolist(), amp_mean=mean.tolist(), amp_stderr=se.tolist(),
                 gamma_fit=float(g), gamma_fit_stderr=g_se, dx=dx, dx_over_lambda=dx / ref['lambda_mfp'],
                 mean_occupancy=n / 8 ** level, gamma_over_ce=float(g / ref['gamma_chapman_enskog']),
                 P_peak=float(samples[:, :, 6].max()),
                 max_energy_ledger_error=float(samples[:, :, 5].max()), wall_cpu_seconds=wall)
        results.append(r)
        print(f"shear {c['label']}: dx/lam={r['dx_over_lambda']:.2f} Nc={r['mean_occupancy']:.3g} "
              f"Gamma={g:.5g}+-{g_se:.2g} Gamma/CE={r['gamma_over_ce']:.4f} Ppeak={r['P_peak']:.3g} wall={wall:.0f}s", flush=True)
    return dict(reference=ref, results=results)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('experiment', choices=['replay', 'ranks', 'subcycle', 'shear'])
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--compiler', default='gfortran')
    p.add_argument('--workers', type=int, default=16)
    p.add_argument('--seeds', type=int, default=256)
    p.add_argument('--shear-seeds', type=int, default=8)
    p.add_argument('--shear-dt', type=float, default=3.125e-4)
    p.add_argument('--shear-end', type=float, default=2.5)
    p.add_argument('--shear-nout', type=int, default=50)
    p.add_argument('--shear-timeout', type=int, default=36000)
    p.add_argument('--shear-quick', action='store_true')
    args = p.parse_args()
    if socket.gethostname().split('.')[0].lower() != 'lageunha':
        p.error('run manually on LagEunha, not the shared login node')
    args.output.mkdir(parents=True, exist_ok=False)
    hashes = {str(f.relative_to(ROOT)): hashlib.sha256(f.read_bytes()).hexdigest() for f in FILES}
    exe = compile_driver(args.output, args.compiler)
    started = time.monotonic()
    with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
        report = dict(replay=exp_replay, ranks=exp_ranks, subcycle=exp_subcycle, shear=exp_shear)[args.experiment](
            pool, exe, args.output, args)
    assert hashes == {str(f.relative_to(ROOT)): hashlib.sha256(f.read_bytes()).hexdigest() for f in FILES}
    report.update(experiment=args.experiment, scope=__doc__, host=socket.gethostname(),
                  compiler=subprocess.check_output([args.compiler, '--version'], text=True).splitlines()[0],
                  source_sha256=hashes, git_head=subprocess.run(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'],
                                                                text=True, capture_output=True).stdout.strip(),
                  wall_seconds=time.monotonic() - started, workers=args.workers, pid=os.getpid())
    (args.output / 'verification.json').write_text(json.dumps(report, indent=2, allow_nan=True) + '\n')
    (args.output / 'COMPLETE').touch()
    print('completed; inspect the flags in verification.json', flush=True)


if __name__ == '__main__':
    main()
