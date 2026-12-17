"""Decompose the measured common-grid FDM force discrepancy by wavenumber."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfftn

from fdm_g434_hjm_parent import field, header, restrict
from fdm_timestep_convergence import poisson_force

EDGES = np.array([0., .5, 1., 2., 4., 8., 16., 32., 64.])


def measure(hjm, wave, baseline):
    reference = header(wave)
    candidate = header(hjm)
    np.testing.assert_allclose([candidate['aexp'], candidate['omega_m']],
                               [reference['aexp'], reference['omega_m']], rtol=1e-11)
    density = field(hjm, ('psi_re',), 256)[0]
    gas = field(hjm, ('uold_1',), 256, group='hydro')[0]
    wave_fields = field(wave, ('psi_re', 'psi_im'), 512)
    wave_density = restrict(np.sum(wave_fields**2, axis=0))
    del wave_fields
    wave_gas = restrict(field(wave, ('uold_1',), 512, group='hydro')[0])
    for left, right in ((density, wave_density), (gas, wave_gas)):
        np.testing.assert_allclose(left.mean(), right.mean(), rtol=1e-6)
    ref_force = poisson_force(wave_density + wave_gas, reference)
    difference = poisson_force(density + gas - wave_density - wave_gas, reference)
    norm = np.linalg.norm(ref_force)
    np.testing.assert_allclose(np.linalg.norm(difference) / norm,
                               baseline['total_force_relative_error'], rtol=1e-8)

    # Include every Fourier mode, including Nyquist planes. The real FFT
    # stores only the nonnegative last-axis frequencies.
    n = len(gas)
    box = 25.
    k = 2*np.pi*np.fft.fftfreq(n)*n/box
    kz = 2*np.pi*np.fft.rfftfreq(n)*n/box
    wave_number = np.sqrt(k[:, None, None]**2 + k[None, :, None]**2 + kz[None, None, :]**2)
    shell = np.searchsorted(EDGES, wave_number, side='right') - 1
    if shell.min() < 0 or shell.max() >= len(EDGES)-1:
        raise ValueError('Shell edges fail to cover the common mesh')
    weights = np.full(len(kz), 2.)
    weights[[0, -1]] = 1.
    weights = weights[None, None, :]
    powers = np.zeros((len(EDGES)-1, 3))
    for ref_axis, delta_axis in zip(ref_force, difference, strict=True):
        ref_k = rfftn(ref_axis, workers=2)
        diff_k = rfftn(delta_axis, workers=2)
        for column, product in enumerate((abs(ref_k)**2, abs(diff_k)**2,
                                          (diff_k*ref_k.conj()).real)):
            powers[:, column] += np.bincount(shell.ravel(), weights=(product*weights).ravel(),
                                              minlength=len(EDGES)-1)
    powers /= n**3
    np.testing.assert_allclose(powers[:, 0].sum(), norm**2, rtol=1e-10)
    np.testing.assert_allclose(powers[:, 1].sum(), np.linalg.norm(difference)**2, rtol=1e-10)
    report = []
    for (lo, hi), (ref_power, err_power, cross) in zip(zip(EDGES[:-1], EDGES[1:]), powers):
        if ref_power > 0.:
            # Orthogonal projection of the discrepancy along the wave vector field.
            amplitude = cross/ref_power
            orthogonal = max(0., err_power-cross**2/ref_power)
            rms_error = np.sqrt(err_power/ref_power)
        else:
            amplitude = orthogonal = rms_error = None
        report.append(dict(k_h_Mpc=[lo, hi], reference_force_variance_fraction=ref_power/powers[:, 0].sum(),
                           difference_force_variance_fraction=err_power/powers[:, 1].sum(),
                           relative_rms_difference=rms_error, parallel_fractional_shift=amplitude,
                           orthogonal_rms_over_reference=None if orthogonal is None else np.sqrt(orthogonal/ref_power)))
    return dict(a=reference['aexp'], mesh=n, total_force_relative_error=float(np.linalg.norm(difference)/norm),
                shells=report)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('hjm', 'wave', 'baseline'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(json.dumps(measure(args.hjm, args.wave, json.loads(args.baseline.read_text())), indent=2,
                     allow_nan=False))
