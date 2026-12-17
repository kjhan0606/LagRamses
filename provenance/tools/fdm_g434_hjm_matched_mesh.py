"""Compare L9 HJM and L9 wave densities, and restrict both to the L8 comparison grid."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from fdm_g434_hjm_parent import compare_density_fields, field, header, restrict, verify_clock


def measure(candidate, reference, previous, wave_log, start=0):
    hd, ref = header(candidate), header(reference)
    np.testing.assert_allclose([hd['aexp'], hd['omega_m']], [ref['aexp'], ref['omega_m']], rtol=1.e-11, atol=0.)
    report = verify_clock(Path('run.log').read_text(errors='replace'), hd['steps'] - start, start=start, levelmin=9)
    wave_clock = verify_clock(wave_log.read_text(errors='replace'), ref['steps'] - start, start=start, levelmin=9, representation='wave')
    native = field(candidate, ('psi_re', 'psi_im'), 512)
    rho, action = native
    gas = field(candidate, ('uold_1',), 512, group='hydro')[0]
    if min(rho.min(), gas.min()) <= 0 or not np.isfinite(action).all():
        raise ValueError('Nonpositive HJM or gas density')
    wave = field(reference, ('psi_re', 'psi_im'), 512)
    wave_rho = np.sum(wave**2, axis=0)
    del wave
    wave_gas = field(reference, ('uold_1',), 512, group='hydro')[0]
    # The saved HJM thermal energy is independently checked before force comparison.
    state = field(candidate, ('uold_2', 'uold_3', 'uold_4', 'uold_5'), 512, group='hydro')
    internal = state[3]-0.5*np.sum(state[:3]**2, axis=0)/gas
    minimum_internal = float(internal.min())
    if minimum_internal <= 0 or not np.isfinite(internal).all():
        raise ValueError('Nonpositive or nonfinite final gas internal energy')
    del state, internal
    native_comparison = compare_density_fields(rho, gas, wave_rho, wave_gas, ref)
    common_comparison = compare_density_fields(restrict(rho), restrict(gas), restrict(wave_rho), restrict(wave_gas), ref)
    coarse = json.loads(previous.read_text())
    np.testing.assert_allclose(coarse['a'], hd['aexp'], rtol=1.e-11, atol=0.)
    with h5py.File(candidate, 'r') as h, h5py.File(reference, 'r') as w:
        clocks = [float(handle['header'].attrs['time'].item()) for handle in (h, w)]
    np.testing.assert_allclose(clocks[0], clocks[1], rtol=1.e-11, atol=1.e-12)
    report.update(a=hd['aexp'], native_mesh=512, comparison_mesh=256,
                  hjm_steps=hd['steps'], wave_steps=ref['steps'], endpoint_code_times=clocks,
                  wave_clock=wave_clock['clock'], minimum_gas_internal_energy=minimum_internal,
                  same_mesh=native_comparison, common_L8=common_comparison,
                  previous_L8_HJM=coarse,
                  common_L8_force_difference_ratio=common_comparison['total_force_relative_error']/coarse['total_force_relative_error'])
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('candidate', 'reference', 'previous', 'wave_log'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--start', type=int, default=0)
    args = parser.parse_args()
    print(json.dumps(measure(args.candidate, args.reference, args.previous, args.wave_log, args.start), indent=2, allow_nan=False))
