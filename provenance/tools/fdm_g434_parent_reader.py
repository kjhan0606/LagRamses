"""Verify the native full-field FDM parent initialization and one accepted step."""
import json
from pathlib import Path
import re

from check_fdm_clock import audit


def values(log,pattern):
    output = [float(value) for value in re.findall(pattern,log)]
    if not output:
        raise ValueError(f'Missing diagnostic {pattern}')
    return output


log = Path('run.log').read_text(errors='replace')
for marker in ('Run completed','IC/namelist omega_b consistent',
               'FFTW3 CPU direct Poisson solver enabled','FFT direct solve DONE',
               'FDM: reading density IC ic9/ic_deltac','FDM: reading velocity IC ic9/ic_velcx',
               'FDM: reading velocity IC ic9/ic_velcy','FDM: reading velocity IC ic9/ic_velcz',
               'RAR_FDM_CLOCK_V1'):
    if marker not in log:
        raise ValueError(f'Missing reader or evolution marker {marker}')
if re.search(r'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|FDM WARNING|nonpositive.*internal energy',log,re.I):
    raise ValueError('Native evolution reports a failure')
for counts in re.findall(r'NaN_CHK[^\n]*uold=\s*(\d+)\s*f=\s*(\d+)\s*d0=\s*(\d+)',log):
    if any(int(count) for count in counts):
        raise ValueError('Native nonfinite state reported')
number = r'([-+0-9.EeDd]+)'
initial = values(log,r'FDM: initial \|psi\|\^2 total mass\s*=\s*'+number)
final = values(log,r'FDM: M_tot=\s*'+number)
expected = 1-.0493017/.315
if len(initial)!=1 or abs(initial[0]/expected-1)>1e-5 or max(abs(m/expected-1) for m in final)>1e-6:
    raise ValueError('Incorrect native wave mass')
if max(final)-min(final)>2e-7*expected:
    raise ValueError('Wave mass conservation failed')
gas = values(log,r'mcons=\s*'+number)
if max(abs(value) for value in gas)>1e-6:
    raise ValueError('Gas mass conservation failed')
scale = values(log,r'Fine step=\s*\d+[^\n]*\ba=\s*'+number)
clock = audit(log.splitlines(),levelmin=9,steps=1)
if not clock['matched'] or min(scale)<.00999 or max(scale)>.01001:
    raise ValueError(f'Uncontrolled or missing accepted evolution: {scale}')
rho = values(log,r'FDM: M_tot=[^\n]*rho_max=\s*'+number)
if min(rho)<=0:
    raise ValueError('Nonpositive wave density maximum')
if list(Path('.').glob('output_[0-9]*')) or list(Path('.').glob('backup_[0-9]*')):
    raise ValueError('Unexpected snapshot or backup')
report = dict(expected_wave_mass=expected,initial_mass=initial,reported_wave_masses=final,
              relative_wave_mass_error=max(abs(m/expected-1) for m in final),
              max_gas_mass_residual=max(abs(value) for value in gas),scale_factors=scale,
              wave_density_maxima=rho,clock=clock,output_dumps=0,backups=0)
Path('reader.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
