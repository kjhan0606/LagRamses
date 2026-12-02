#!/usr/bin/env python3
"""Isolate CAMB thermal-history and integration effects in archived GR settings."""

import argparse
import json
import math
from pathlib import Path

import numpy as np


H = 0.6736
KMAX_MPC_INV = 40.0
PARENT_BAND_EDGE = math.sqrt(3) * math.pi * 256 / 25
COARSE = 1600
FINE = 3200
FIXED_MAXQ = KMAX_MPC_INV * math.exp(1 / FINE)
ADJUSTED_COARSE_KMAX = FIXED_MAXQ * math.exp(-1 / COARSE)
TRANSFER_NAMES = ('delta_baryon', 'v_newtonian_baryon')
THERMAL_NAMES = ('x_e', 'opacity', 'cs2b', 'T_b')
CASES = {
    'coarse': (COARSE, KMAX_MPC_INV, 1.0),
    'fine': (FINE, KMAX_MPC_INV, 1.0),
    'coarse_fixed': (COARSE, ADJUSTED_COARSE_KMAX, 1.0),
    'coarse_fixed_tighter': (COARSE, ADJUSTED_COARSE_KMAX, 1.2),
}


def solve(case, run):
    import camb

    sampling, kmax, tolerance_boost = CASES[case]
    run.mkdir()
    params = camb.CAMBparams()
    params.set_cosmology(H0=100 * H, ombh2=0.0493017 * H**2, omch2=0.0, omk=0.0,
                         tau=0.0544, TCMB=2.7255, mnu=0.0, num_massive_neutrinos=0, nnu=3.046)
    params.InitPower.set_params(ns=0.965, As=2.1e-9)
    params.set_accuracy(AccuracyBoost=5, lAccuracyBoost=10, lSampleBoost=5)
    params.Accuracy.IntTolBoost = tolerance_boost
    params.set_matter_power(redshifts=[49.0, 0.0], kmax=kmax, k_per_logint=sampling, nonlinear=False)
    params.NonLinear = camb.model.NonLinear_none
    camb.set_feedback_level(1)
    results = camb.get_results(params)
    effective = results.Params
    effective_kmax = effective.Transfer.kmax
    effective_sampling = effective.Transfer.k_per_logint
    guard_maxq = effective_kmax * math.exp(1 / effective_sampling)
    cmb_maxq = effective.max_eta_k / results.tau0 if effective.WantCls else effective_kmax
    if (effective_sampling != sampling or effective_kmax != kmax or guard_maxq <= cmb_maxq
            or effective.Accuracy.IntTolBoost != tolerance_boost or not effective.Transfer.high_precision):
        raise ValueError('effective CAMB settings do not give the intended InitVars branch and tolerance')
    if not np.array_equal(np.asarray(results.transfer_redshifts), [49.0, 0.0]):
        raise ValueError('unexpected CAMB transfer epochs')

    transfer = results.get_matter_transfer_data()
    q = transfer.q  # Fortran double precision, k in Mpc^-1 in this flat model.
    values = np.column_stack([transfer.transfer_z(name, z_index=0) for name in TRANSFER_NAMES])
    if (q.ndim != 1 or not np.isfinite(q).all() or np.any(np.diff(q) <= 0)
            or q[0] / H >= 16 or q[-1] / H < PARENT_BAND_EDGE or not np.isfinite(values).all()):
        raise ValueError('invalid or incomplete parent-band transfer')
    sampled_eta = np.geomspace(1e-3, 1e4, 2048)
    thermal = results.get_background_time_evolution(sampled_eta, list(THERMAL_NAMES), format='array')
    if results.tau0 <= sampled_eta[-1] or not np.isfinite(thermal).all() or np.any(thermal[:, (0, 1, 3)] <= 0):
        raise ValueError('invalid sampled thermal history')

    np.savez_compressed(run / 'samples.npz', q_Mpc_inv=q, transfer=values, eta_Mpc=sampled_eta, thermal=thermal)
    settings = {
        'case': case,
        'camb_version': camb.__version__,
        'camb_module': camb.__file__,
        'h': H,
        'omega_b': 0.0493017,
        'omega_cdm': 0.0,
        'redshift': 49.0,
        'requested_kmax_Mpc_inv': kmax,
        'last_k_h_Mpc': float(q[-1] / H),
        'k_per_logint': effective_sampling,
        'integration_tolerance_boost': effective.Accuracy.IntTolBoost,
        'cmb_or_nominal_maxq_Mpc_inv': cmb_maxq,
        'init_vars_maxq_Mpc_inv': guard_maxq,
        'init_vars_tau_start_Mpc': 0.001 / guard_maxq,
        'transfer_fields': TRANSFER_NAMES,
        'thermal_fields': THERMAL_NAMES,
    }
    (run / 'settings.json').write_text(json.dumps(settings, indent=2, allow_nan=False) + '\n')


def compare_pair(first, second):
    # exp(i/1600) and exp(2i/3200) should give the same q up to roundoff.
    finder = np.searchsorted(second['q_Mpc_inv'], first['q_Mpc_inv'])
    q = first['q_Mpc_inv']
    other_q = second['q_Mpc_inv']
    left = np.maximum(finder - 1, 0)
    right = np.minimum(finder, len(other_q) - 1)
    nearest = np.where(abs(other_q[left] - q) < abs(other_q[right] - q), left, right)
    matched = np.isclose(q, other_q[nearest], rtol=8 * np.finfo(float).eps, atol=0)
    k_h = q / H
    bands = []
    for low, high in ((16, 32), (32, PARENT_BAND_EDGE)):
        band = (k_h >= low) & (k_h < high)
        indices = np.flatnonzero(band & matched)
        if len(indices) != np.count_nonzero(band) or len(indices) == 0:
            raise ValueError(f'shared CAMB nodes do not cover the first table in {low:g}–{high:g} h/Mpc')
        candidate = first['transfer'][indices]
        reference = second['transfer'][nearest[indices]]
        scale = np.sqrt(np.mean(reference**2, axis=0, dtype=float))
        rms = np.sqrt(np.mean((candidate - reference)**2, axis=0, dtype=float)) / scale
        sign = np.sign(candidate) != np.sign(reference)
        eligible = abs(reference) >= 0.01 * scale
        bands.append({
            'k_h_Mpc': [low, high],
            'matched_nodes': len(indices),
            'rms_over_reference_rms': dict(zip(TRANSFER_NAMES, rms.tolist())),
            'nonzero_sign_disagreement_fraction': {
                name: float(np.mean(sign[eligible[:, index], index]))
                for index, name in enumerate(TRANSFER_NAMES)
            },
        })
    if not np.array_equal(first['eta_Mpc'], second['eta_Mpc']):
        raise ValueError('thermal histories use different time probes')
    thermal_reference = second['thermal']
    thermal_scale = np.max(np.abs(thermal_reference), axis=0)
    thermal_denominator = np.maximum(np.abs(thermal_reference), thermal_scale * 1e-12)
    thermal_difference = np.max(np.abs(first['thermal'] - thermal_reference) / thermal_denominator, axis=0)
    return {'shared_transfer_bands': bands,
            'sampled_thermal_max_fractional_difference': dict(zip(THERMAL_NAMES, thermal_difference.tolist()))}


def compare(root):
    settings, data = {}, {}
    for case in CASES:
        run = root / case
        settings[case] = json.loads((run / 'settings.json').read_text())
        with np.load(run / 'samples.npz') as arrays:
            data[case] = dict(arrays)
    nominal_q = settings['coarse']['init_vars_maxq_Mpc_inv']
    if nominal_q <= FIXED_MAXQ or any(
        not math.isclose(settings[case]['init_vars_maxq_Mpc_inv'], FIXED_MAXQ, rel_tol=1e-14)
        for case in ('fine', 'coarse_fixed', 'coarse_fixed_tighter')
    ):
        raise ValueError('unexpected variable or fixed InitVars maxq')
    report = {
        'scope': 'Baryon-only GR at z=49, diagnostic parent-band solver comparison on native CAMB nodes.',
        'settings': settings,
        'vary_sampling_and_thermal_start': compare_pair(data['coarse'], data['fine']),
        'vary_sampling_with_fixed_thermal_start': compare_pair(data['coarse_fixed'], data['fine']),
        'vary_thermal_start_at_fixed_sampling': compare_pair(data['coarse'], data['coarse_fixed']),
        'tighten_integration_tolerance_at_fixed_sampling_and_thermal_start': compare_pair(
            data['coarse_fixed'], data['coarse_fixed_tighter']
        ),
    }
    with (root / 'comparison.json').open('x') as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write('\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    solve_parser = commands.add_parser('solve')
    solve_parser.add_argument('case', choices=CASES)
    solve_parser.add_argument('directory', type=Path)
    commands.add_parser('compare').add_argument('directory', type=Path)
    args = parser.parse_args()
    if args.command == 'solve':
        solve(args.case, args.directory)
    else:
        compare(args.directory)


if __name__ == '__main__':
    main()
