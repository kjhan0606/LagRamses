"""Verify the all-fluid FDM parent against the resolved wave at the same epoch."""
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np

from analyze_qumond_spherical_reference import read_uniform_gravity_fields
from check_fdm_clock import audit
from fdm_timestep_convergence import poisson_force

WAVE_FRACTION = 1-.0493017/.315


def verify_clock(log, steps, start=0, levelmin=8, representation='hjm'):
    markers=('Run completed','FFT direct solve DONE','RAR_FDM_CLOCK_V1')
    if start:
        markers+=('HDF5 AMR restore done.','HDF5 hydro restore done.','HDF5 poisson restore done.',
                  'HDF5: streaming restore with saved Hilbert ownership','FDM state restored through HDF5 streaming path')
    else:
        markers+=('IC/namelist omega_b consistent',)
    for marker in markers:
        if marker not in log:
            raise ValueError(f'Native HJM marker absent: {marker}')
    if re.search(r'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|FDM WARNING|nonpositive.*internal energy',log,re.I):
        raise ValueError('Native HJM evolution failed')
    clock=audit(log.splitlines(),levelmin=levelmin,steps=steps,start=start)
    if not clock['matched'] or clock['levels'][levelmin]['representation']!=representation:
        raise ValueError('FDM and gas clocks differ')
    masses=[float(value) for value in re.findall(r'FDM: M_tot=\s*([-+0-9.Ee]+)',log)]
    gas=[float(value) for value in re.findall(r'mcons=\s*([-+0-9.Ee]+)',log)]
    if not masses or not gas or max(abs(m/WAVE_FRACTION-1) for m in masses)>1.e-6 or max(map(abs,gas))>1.e-6:
        raise ValueError('HJM or gas mass conservation failed')
    return dict(clock=clock,max_wave_mass_error=max(abs(m/WAVE_FRACTION-1) for m in masses),
                max_gas_mass_error=max(map(abs,gas)))


def restrict(field):
    return field.reshape(256,2,256,2,256,2).mean(axis=(1,3,5))


def header(path):
    with h5py.File(path,'r') as h:
        attrs=h['header'].attrs
        return dict(aexp=float(attrs['aexp'].item()),omega_m=float(attrs['omega_m'].item()),steps=int(attrs['nstep_coarse'].item()))


def field(path,names,n,group='gravity'):
    values,_,box,mesh=read_uniform_gravity_fields(path,names,group=group)
    if box!=1. or mesh!=n:
        raise ValueError('Unexpected HJM or wave snapshot mesh')
    return values


def compare(hjm,reference,start=0):
    hd,ref=header(hjm),header(reference)
    np.testing.assert_allclose([hd['aexp'],hd['omega_m']],[ref['aexp'],ref['omega_m']],rtol=1e-11,atol=0.)
    report=verify_clock(Path('run.log').read_text(errors='replace'),hd['steps']-start,start)
    data=field(hjm,('psi_re','psi_im'),256)
    rho,action=data[0],data[1]
    gas=field(hjm,('uold_1',),256,group='hydro')[0]
    wave=field(reference,('psi_re','psi_im'),512)
    wave_rho=restrict(np.sum(wave**2,axis=0))
    del wave
    wave_gas=restrict(field(reference,('uold_1',),512,group='hydro')[0])
    if min(rho.min(),gas.min())<=0 or not np.isfinite(action).all():
        raise ValueError('Nonpositive HJM or gas density')
    report.update(a=hd['aexp'],hjm_steps=hd['steps'],wave_steps=ref['steps'],mesh=256,wave_mesh=512,
                  **compare_density_fields(rho,gas,wave_rho,wave_gas,ref))
    return report


def compare_density_fields(rho,gas,wave_rho,wave_gas,ref):
    """Apply the same density and force metric to fields on a common grid."""
    for candidate,reference_field in ((rho,wave_rho),(gas,wave_gas)):
        np.testing.assert_allclose(candidate.mean(),reference_field.mean(),rtol=1.e-6,atol=0.)
    amplitude=np.sqrt(rho)
    lap=sum(np.roll(amplitude,1,axis=i)+np.roll(amplitude,-1,axis=i)-2*amplitude for i in range(3))
    curvature=abs(lap/amplitude)
    force=poisson_force(wave_rho+wave_gas,ref)
    denominator=np.linalg.norm(force)
    gas_force=poisson_force(gas-wave_gas,ref)
    dark_force=poisson_force(rho-wave_rho,ref)
    return dict(gas_density_relative_error=float(np.linalg.norm(gas-wave_gas)/np.linalg.norm(wave_gas-wave_gas.mean())),
        fdm_density_relative_error=float(np.linalg.norm(rho-wave_rho)/np.linalg.norm(wave_rho-wave_rho.mean())),
        gas_force_relative_error=float(np.linalg.norm(gas_force)/denominator),
        fdm_force_relative_error=float(np.linalg.norm(dark_force)/denominator),
        total_force_relative_error=float(np.linalg.norm(gas_force+dark_force)/denominator),
        min_dark_density=float(rho.min()),hjm_cq_max=float(curvature.max()),
        volume_fraction_cq_over_0_03=float(np.mean(curvature>.03)),
        volume_fraction_cq_over_0_5=float(np.mean(curvature>.5)))


if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='gate':
        report=verify_clock(Path('run.log').read_text(errors='replace'),1)
    elif mode=='target':
        report=compare(Path(sys.argv[2]),Path(sys.argv[3]),int(sys.argv[4]) if len(sys.argv)>4 else 0)
    else:
        raise ValueError(mode)
    print(json.dumps(report,indent=2,allow_nan=False))
