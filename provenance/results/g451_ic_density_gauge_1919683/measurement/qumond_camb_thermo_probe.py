#!/usr/bin/env python3
"""Isolate CAMB thermal-history and integration effects in archived GR settings."""

import argparse
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np


LCDM_SHA = "fe6282a9c192146ce1dcea1fe8f682c5b1b325b0eacf27ceccc8e509242cb6b3"
H = 0.6736
PARENT_BAND_EDGE = math.sqrt(3) * math.pi * 256 / 25
TRANSFER_NAMES = ('delta_baryon', 'v_newtonian_baryon')
THERMAL_NAMES = ('x_e', 'opacity', 'cs2b', 'T_b')
PROFILE_SAMPLING = {
    'parent': (40.0, 1600, 3200, 8),
    'zoom': (640.0, 256, 512, 12),
    'zoom99': (640.0, 256, 512, 12),
    'zoom99_l13': (1280.0, 256, 512, 13),
}


def target_epoch(profile):
    return 99.0 if profile.startswith('zoom99') else 49.0


def profile_settings(profile):
    kmax, coarse, fine, finest_level = PROFILE_SAMPLING[profile]
    fixed_maxq = kmax * math.exp(1 / fine)
    adjusted_coarse_kmax = fixed_maxq * math.exp(-1 / coarse)
    cases = {'fine': (fine, kmax, 1.0), 'coarse_fixed': (coarse, adjusted_coarse_kmax, 1.0)}
    if profile == 'parent':
        cases['coarse'] = (coarse, kmax, 1.0)
        cases['coarse_fixed_tighter'] = (coarse, adjusted_coarse_kmax, 1.2)
    else:
        cases['fine_tighter'] = (fine, kmax, 1.2)
    band_edges = [16, 32] + [PARENT_BAND_EDGE * 2**(level - 8) for level in range(8, finest_level + 1)]
    return cases, fixed_maxq, band_edges


def solve(profile, case, run, *, background_boost=None, transfer_names=TRANSFER_NAMES):
    import camb

    cases, _, band_edges = profile_settings(profile)
    sampling, kmax, tolerance_boost = cases[case]
    run.mkdir()
    params = camb.CAMBparams()
    params.set_cosmology(H0=100 * H, ombh2=0.0493017 * H**2, omch2=0.0, omk=0.0,
                         tau=0.0544, TCMB=2.7255, mnu=0.0, num_massive_neutrinos=0, nnu=3.046)
    params.InitPower.set_params(ns=0.965, As=2.1e-9)
    params.set_accuracy(AccuracyBoost=5, lAccuracyBoost=10, lSampleBoost=5)
    params.Accuracy.IntTolBoost = tolerance_boost
    if background_boost is not None:
        if background_boost not in (2.,4.) or params.Accuracy.BackgroundTimeStepBoost!=1.:
            raise ValueError("Unexpected background time sampling")
        params.Accuracy.BackgroundTimeStepBoost = background_boost
    redshift = target_epoch(profile)
    params.set_matter_power(redshifts=[redshift, 0.0], kmax=kmax, k_per_logint=sampling, nonlinear=False)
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
    if not np.array_equal(np.asarray(results.transfer_redshifts), [redshift, 0.0]):
        raise ValueError('unexpected CAMB transfer epochs')

    transfer = results.get_matter_transfer_data()
    q = transfer.q  # Fortran double precision, k in Mpc^-1 in this flat model.
    values = np.column_stack([transfer.transfer_z(name, z_index=0) for name in transfer_names])
    first_fft_k = 2 * math.pi / 25
    if (q.ndim != 1 or not np.isfinite(q).all() or np.any(np.diff(q) <= 0)
            or not 0 < q[0] / H <= first_fft_k or q[-1] / H < band_edges[-1]
            or not np.isfinite(values).all()):
        raise ValueError('invalid or incomplete transfer table for the requested Fourier band')
    sampled_eta = np.geomspace(1e-3, 1e4, 2048)
    thermal = results.get_background_time_evolution(sampled_eta, list(THERMAL_NAMES), format='array')
    if results.tau0 <= sampled_eta[-1] or not np.isfinite(thermal).all() or np.any(thermal[:, (0, 1, 3)] <= 0):
        raise ValueError('invalid sampled thermal history')

    np.savez_compressed(run / 'samples.npz', redshift=redshift, q_Mpc_inv=q, transfer=values, eta_Mpc=sampled_eta, thermal=thermal)
    settings = {
        'case': case,
        'profile': profile,
        'camb_version': camb.__version__,
        'camb_module': camb.__file__,
        'h': H,
        'H_km_s_Mpc': float(results.hubble_parameter(redshift)),
        'omega_b': 0.0493017,
        'omega_cdm': 0.0,
        'redshift': redshift,
        'requested_kmax_Mpc_inv': kmax,
        'last_k_h_Mpc': float(q[-1] / H),
        'k_per_logint': effective_sampling,
        'integration_tolerance_boost': effective.Accuracy.IntTolBoost,
        'cmb_or_nominal_maxq_Mpc_inv': cmb_maxq,
        'init_vars_maxq_Mpc_inv': guard_maxq,
        'init_vars_tau_start_Mpc': 0.001 / guard_maxq,
        'transfer_fields': transfer_names,
        'thermal_fields': THERMAL_NAMES,
    }
    if background_boost is not None:
        if effective.Accuracy.BackgroundTimeStepBoost != background_boost:
            raise ValueError("Background time sampling changed")
        settings['background_boost'] = background_boost
    (run / 'settings.json').write_text(json.dumps(settings, indent=2, allow_nan=False) + '\n')


def compare_pair(first, second, band_edges, check_interpolation=False):
    # With a factor of two in sampling, coarse nodes should match even fine nodes.
    finder = np.searchsorted(second['q_Mpc_inv'], first['q_Mpc_inv'])
    q = first['q_Mpc_inv']
    other_q = second['q_Mpc_inv']
    left = np.maximum(finder - 1, 0)
    right = np.minimum(finder, len(other_q) - 1)
    nearest = np.where(abs(other_q[left] - q) < abs(other_q[right] - q), left, right)
    matched = np.isclose(q, other_q[nearest], rtol=8 * np.finfo(float).eps, atol=0)
    k_h = q / H
    if check_interpolation:
        from scipy.interpolate import CubicSpline

        # Resample the fine solution itself. This leaves the ODE solution fixed.
        shared = nearest[matched]
        fine_x = np.log(other_q)
        reconstructed = CubicSpline(fine_x[shared], second['transfer'][shared],
                                    bc_type='natural', extrapolate=False)
        unshared = np.ones(len(other_q), dtype=bool)
        unshared[shared] = False
        fine_k_h = other_q / H

    bands = []
    for low, high in zip(band_edges, band_edges[1:]):
        band = (k_h >= low) & (k_h < high)
        indices = np.flatnonzero(band & matched)
        if len(indices) != np.count_nonzero(band) or len(indices) == 0:
            raise ValueError(f'shared CAMB nodes do not cover the first table in {low:g}–{high:g} h/Mpc')
        result = {
            'k_h_Mpc': [low, high],
            'matched_nodes': len(indices),
            **transfer_difference(first['transfer'][indices], second['transfer'][nearest[indices]]),
        }
        if check_interpolation:
            held_out = unshared & (fine_k_h >= low) & (fine_k_h < high)
            result['fine_nodes_reconstructed_from_shared_nodes'] = {
                'held_out_nodes': int(np.count_nonzero(held_out)),
                **transfer_difference(reconstructed(fine_x[held_out]), second['transfer'][held_out]),
            }
        bands.append(result)
    if not np.array_equal(first['eta_Mpc'], second['eta_Mpc']):
        raise ValueError('thermal histories use different time probes')
    thermal_reference = second['thermal']
    thermal_scale = np.max(np.abs(thermal_reference), axis=0)
    thermal_denominator = np.maximum(np.abs(thermal_reference), thermal_scale * 1e-12)
    thermal_difference = np.max(np.abs(first['thermal'] - thermal_reference) / thermal_denominator, axis=0)
    return {'shared_transfer_bands': bands,
            'sampled_thermal_max_fractional_difference': dict(zip(THERMAL_NAMES, thermal_difference.tolist()))}


def transfer_difference(candidate, reference):
    candidate, reference = np.asarray(candidate, dtype=float), np.asarray(reference, dtype=float)
    if not len(reference) or not np.isfinite(candidate).all() or not np.isfinite(reference).all():
        raise ValueError('missing or nonfinite transfer comparisons')
    scale = np.sqrt(np.mean(reference**2, axis=0))
    if np.any(scale <= 0):
        raise ValueError('transfer reference has a zero band RMS')
    rms = np.sqrt(np.mean((candidate - reference)**2, axis=0)) / scale
    sign = np.sign(candidate) != np.sign(reference)
    eligible = abs(reference) >= 0.01 * scale
    return {
        'rms_over_reference_rms': dict(zip(TRANSFER_NAMES, rms.tolist())),
        'nonzero_sign_disagreement_fraction': {
            name: float(np.mean(sign[eligible[:, index], index]))
            for index, name in enumerate(TRANSFER_NAMES)
        },
    }


def lattice_shells(n, pitch):
    """Count full complex FFT modes by squared integer radius, excluding DC."""
    from scipy.fft import next_fast_len, rfft, irfft

    if not isinstance(n,int) or n<2 or n%2 or not 0<pitch<np.inf:
        raise ValueError("Expected an even cubic lattice and positive cell width")
    m = n//2
    counts = np.bincount(np.arange(-m,m,dtype=np.int64)**2)
    size = 3*m*m+1
    length = next_fast_len(size)
    raw = irfft(rfft(counts,length)**3,length)[:size]
    multiplicity = np.rint(raw).astype(np.int64)
    if (not np.allclose(raw,multiplicity,rtol=0,atol=1.e-4) or multiplicity.min()<0
            or multiplicity.sum()!=n**3 or multiplicity[0]!=1 or multiplicity[-1]!=1):
        raise ArithmeticError("Invalid FFT multiplicities")
    shells = np.flatnonzero(multiplicity)[1:]
    return 2*np.pi*np.sqrt(shells)/(n*pitch),multiplicity[shells]


def lcdm_reference(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != LCDM_SHA:
        raise ValueError("Wrong Group 434 reference checksum")
    table = np.loadtxt(io.BytesIO(raw))
    if table.shape != (1748, 13) or not np.isfinite(table).all():
        raise ValueError("Invalid Group 434 transfer table")
    return dict(q_Mpc_inv=table[:, 0]*H, transfer=table[:, [2, 11]])


def lcdm_hubble99():
    import camb
    params = camb.CAMBparams()
    params.set_cosmology(H0=100*H, ombh2=.0493017*H**2, omch2=(.315-.0493017)*H**2,
                         omk=0., tau=.0544, TCMB=2.7255, mnu=0., num_massive_neutrinos=0, nnu=3.046)
    return float(camb.get_background(params, no_thermo=True).hubble_parameter(99.))


def lattice_comparison(data,edges,*,n=1272,pitch=25/4096,pairs=None):
    """Expected pre-filter transfer changes on the requested periodic convolution grid."""
    from scipy.interpolate import CubicSpline

    k,counts = lattice_shells(n,pitch)
    if not np.isclose(k[-1],edges[-1],rtol=1.e-14,atol=0):
        raise ValueError("Wrong zoom corner")
    def interpolate(case):
        x = np.asarray(case["q_Mpc_inv"],float)/H
        values = np.asarray(case["transfer"],float)
        if (x.ndim!=1 or values.shape!=(len(x),2) or len(x)<2 or not np.isfinite(x).all()
                or not np.isfinite(values).all() or np.any(np.diff(x)<=0)
                or not 0<x[0]<=k[0] or k[-1]>x[-1]):
            raise ValueError("Missing zoom transfer support")
        result = []
        for y in values.T:
            fixed_sign = np.all(y>0) or np.all(y<0)
            spline = CubicSpline(np.log(x),np.log(np.abs(y)) if fixed_sign else y,
                                 bc_type="natural",extrapolate=False)
            v = spline(np.log(k))
            result.append(np.sign(y[0])*np.exp(v) if fixed_sign else v)
        return np.asarray(result)
    include_power = pairs is not None
    if pairs is None:
        pairs = [("sampling","coarse_fixed","fine"), ("tolerance","fine","fine_tighter")]
        if "lcdm" in data:
            pairs.append(("baryon_gr_over_lcdm","fine_tighter","lcdm"))
    keys = {name for _, first, second in pairs for name in (first, second)}
    curves = {key:interpolate(data[key]) for key in sorted(keys)}

    bands = []
    # The final bin includes the unique triple Nyquist mode.
    bins = np.searchsorted(edges[:-1],k,side="right")
    for i,(lo,hi) in enumerate(zip([0.,*edges[:-1]],edges)):
        use = bins==i
        if not use.any():
            continue
        row = dict(k_h_Mpc=[lo,hi],modes=int(counts[use].sum()))
        for label,first,second in pairs:
            stats = row[label] = {}
            for name,col,exponent in (("density",0,.965),("convergence",1,.965),
                                      ("speed_fourier_norm",1,.965-2)):
                w = counts[use]*k[use]**exponent
                a,b = curves[first][col,use],curves[second][col,use]
                if second == "lcdm" and name == "speed_fourier_norm":
                    # aH/k converts CAMB convergence to peculiar speed.
                    # At identical epoch and k the common a/k cancels.
                    a = a * data[first]["H_km_s_Mpc"]
                    b = b * data[second]["H_km_s_Mpc"]
                p,q = np.sum(w*a*a),np.sum(w*b*b)
                if not np.isfinite([p,q]).all() or min(p,q)<=0:
                    raise ValueError("Invalid zoom transfer power")
                stats[name] = dict(rms_ratio=float(np.sqrt(p/q)),
                                   correlation=float(np.sum(w*a*b)/np.sqrt(p*q)),
                                   residual_over_reference_rms=float(np.sqrt(np.sum(w*(a-b)**2)/q)),
                                   opposite_sign_reference_power_fraction=float(np.sum(w*(a*b<0)*b*b)/q))
                if include_power:
                    stats[name]["reference_power_weight"] = float(q)
        bands.append(row)
    if sum(b["modes"] for b in bands)!=n**3-1:
        raise ArithmeticError("Missing zoom modes")
    return dict(padded_mesh=n,cell_mpc_over_h=pitch,ns=.965,bands=bands)


def enclosing_lattices(data, edges):
    """Group 434 job 1746560 convolution grids, not the output GRAFIC array shapes."""
    levels = {}
    for level, n in enumerate((256,248,408,728,1368),8):
        levels[str(level)] = lattice_comparison(data,edges[:level-5],n=n,pitch=25/2**level)
    return levels


def compare(profile, root):
    cases, fixed_maxq, band_edges = profile_settings(profile)
    settings, data = {}, {}
    for case, (sampling, kmax, tolerance) in cases.items():
        run = root / case
        settings[case] = json.loads((run / 'settings.json').read_text())
        saved = settings[case]
        if (saved['redshift'] != target_epoch(profile) or saved['case'] != case or saved['profile'] != profile or saved['k_per_logint'] != sampling
                or saved['requested_kmax_Mpc_inv'] != kmax or saved['integration_tolerance_boost'] != tolerance):
            raise ValueError(f'wrong parameters for {profile} case {case}')
        expected_maxq = kmax * math.exp(1 / sampling) if case == 'coarse' else fixed_maxq
        if not math.isclose(saved['init_vars_maxq_Mpc_inv'], expected_maxq, rel_tol=1e-14):
            raise ValueError(f'unexpected InitVars maxq for {profile} case {case}')
        with np.load(run / 'samples.npz') as arrays:
            if arrays["redshift"].item()!=target_epoch(profile):
                raise ValueError("Transfer array epoch mismatch")
            data[case] = dict(arrays)
    report = {
        'scope': f'Baryon-only GR at z={target_epoch(profile):g}, diagnostic CAMB comparison.',
        'profile': profile,
        'band_edges_h_Mpc': band_edges,
        'settings': settings,
        'vary_sampling_with_fixed_thermal_start': compare_pair(
            data['coarse_fixed'], data['fine'], band_edges, check_interpolation=profile != 'parent'),
    }
    if profile == 'parent':
        report['vary_sampling_and_thermal_start'] = compare_pair(data['coarse'], data['fine'], band_edges)
        report['vary_thermal_start_at_fixed_sampling'] = compare_pair(
            data['coarse'], data['coarse_fixed'], band_edges)
        tolerance_pair = ('coarse_fixed', 'coarse_fixed_tighter')
    else:
        tolerance_pair = ('fine', 'fine_tighter')
        if profile == 'zoom99':
            ref = data["lcdm"] = lcdm_reference(root / "lcdm_z99.dat")
            h_lcdm = ref["H_km_s_Mpc"] = lcdm_hubble99()
            h_b = data["fine_tighter"]["H_km_s_Mpc"] = settings["fine_tighter"]["H_km_s_Mpc"]
            if not (0 < h_b < h_lcdm < math.inf):
                raise ValueError("Invalid z99 expansion rates")
            report["reference"] = dict(job=1746560, sha256=LCDM_SHA, H_km_s_Mpc=h_lcdm,
                                       redshift=99, numerator="fine_tighter", denominator="lcdm",
                                       scope="Same primordial spectrum, before MUSIC normalization and filters")
            report['enclosing_lattices'] = enclosing_lattices(data,band_edges)
        elif profile == 'zoom99_l13':
            report['zoom_lattice'] = lattice_comparison(data,band_edges,n=8192,pitch=25/8192)
        else:
            report['zoom_lattice'] = lattice_comparison(data,band_edges)
    report['tighten_integration_tolerance_at_fixed_sampling_and_thermal_start'] = compare_pair(
        data[tolerance_pair[0]], data[tolerance_pair[1]], band_edges)
    with (root / 'comparison.json').open('x') as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write('\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=PROFILE_SAMPLING, default='parent')
    commands = parser.add_subparsers(dest='command', required=True)
    solve_parser = commands.add_parser('solve')
    solve_parser.add_argument('case')
    solve_parser.add_argument('directory', type=Path)
    commands.add_parser('compare').add_argument('directory', type=Path)
    args = parser.parse_args()
    if args.command == 'solve':
        if args.case not in profile_settings(args.profile)[0]:
            solve_parser.error(f'unknown {args.profile} case: {args.case}')
        solve(args.profile, args.case, args.directory)
    else:
        compare(args.profile, args.directory)


if __name__ == '__main__':
    main()
