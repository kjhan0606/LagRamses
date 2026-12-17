"""Sample the verified L8 FDM and gas Fourier fields on an L9 GRAFIC grid."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn

from fdm_g434_phase_resolution import input_modes, cube_at
from paired_parent_ic import store
from qumond_parent_spectra import BOX, N, correlations, lattice


def main(source, phase_check):
    report = json.loads(phase_check.read_text())
    selected, = [row for row in report if row['mesh']==2*N and row['input_mode_mesh']==N]
    if (any(row['fraction_over_pi']!=0 or row['spectral_velocity_rms_error']>=.001 for row in selected['axes'])
            or selected['wave_power_outer_nyquist_fraction']>=.001):
        raise ValueError('FDM wave sampling gate failed')
    mask, wave, _, weights = lattice(N, BOX)
    indices = np.rint(np.asarray(wave)*BOX/(2*np.pi)).astype(int)
    n = 2*N
    translation = np.exp(1j*np.pi*indices.sum(axis=0)*(1/n-1/N))
    folder = Path('ic')
    folder.mkdir()
    report = {}
    fields = ('deltab','deltac','velbx','velby','velbz','velcx','velcy','velcz')
    for field in fields:
        name = 'ic_'+field
        expected = input_modes(source/name,mask)*translation
        cube = cube_at(expected,indices,n)
        if field.startswith('delta') and cube.min()<=-1:
            raise ValueError('Nonpositive interpolated density')
        result = store(folder/name,cube,.315,scale_factor=.01)
        # Re-evaluate the stored float32 realization at precisely the original
        # signed modes with the L9 cell-centre translation.
        replay = rfftn(cube.astype('<f4'),workers=2)[tuple(indices[::-1])]/n**3
        measured = correlations(replay,expected,weights)
        if measured['residual_over_second_rms']>3e-6:
            raise ValueError(f'Changed signed phase or amplitude in {name}')
        report[name] = dict(**result,replay=measured)
        print(name,json.dumps(report[name],allow_nan=False),flush=True)
    Path('resampling.json').write_text(json.dumps(dict(input_mesh=N,output_mesh=n,z=99,
        added_modes=False,fields=report),indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
