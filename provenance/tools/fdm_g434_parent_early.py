"""Inspect the first evolved common-phase FDM cosmological parent snapshot."""
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np
from scipy.fft import fftn, fftfreq, rfftn

from analyze_qumond_spherical_reference import read_uniform_gravity_fields
from check_fdm_clock import audit
from fdm_g434_phase_resolution import input_modes
from qumond_parent_spectra import BOX, EDGES, N, correlations, lattice


def evolution_spectra(field, source, name, fraction, a):
    mask, wave, k, weights = lattice(N,BOX)
    index = np.rint(np.asarray(wave)*BOX/(2*np.pi)).astype(int)
    n = field.shape[0]
    initial = input_modes(source/name,mask)
    # Snapshot reader uses x,y,z axis order. GRAFIC and the stored rFFT use z,y,x.
    density = field.T/fraction-1
    spectrum = rfftn(density,workers=2)/n**3
    # Correct the L9/L8 cell-centre phase difference before comparing signed modes.
    translation = np.exp(1j*np.pi*index.sum(axis=0)*(1/n-1/N))
    evolved = spectrum[tuple(index[::-1])]/translation
    bands = []
    for lo,hi in zip(EDGES,EDGES[1:]):
        take = (k>=lo)&(k<hi)
        bands.append(dict(k_h_Mpc=[lo,hi],**correlations(evolved[take],initial[take],weights[take])))
    variance = float(np.mean((density-density.mean())**2))
    supported = float(np.sum(weights*abs(evolved)**2))
    return dict(a=a,initial_mode_power_fraction=supported/variance,contrast_rms=np.sqrt(variance),bands=bands)


def main(snapshot, source, start=0, target=1/96):
    with h5py.File(snapshot,'r') as h:
        attrs = h['header'].attrs
        a = float(np.asarray(attrs['aexp']).item())
        steps = int(np.asarray(attrs['nstep_coarse']).item())
        om = float(np.asarray(attrs['omega_m']).item())
    np.testing.assert_allclose(a,target,rtol=2e-11,atol=0.)
    if steps-start<2 or steps-start>128 or abs(om-.315)>1.e-6:
        raise ValueError('Unexpected target epoch or step count')
    log = Path('run.log').read_text(errors='replace')
    clock = audit(log.splitlines(),levelmin=9,steps=steps-start,start=start)
    if not clock['matched'] or clock['levels'][9]['representation']!='wave':
        raise ValueError('Wave and gas clocks failed to match')
    markers=('Run completed','FFT direct solve DONE')
    if start:
        markers+=('HDF5 AMR restore done.','HDF5 hydro restore done.','HDF5 poisson restore done.')
    else:
        markers+=('IC/namelist omega_b consistent',)
    for marker in markers:
        if marker not in log:
            raise ValueError(f'Missing native marker {marker}')
    if re.search(r'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|FDM WARNING|nonpositive.*internal energy',log,re.I):
        raise ValueError('Native evolution failure')
    raw,_,box,n = read_uniform_gravity_fields(snapshot,('psi_re','psi_im'))
    gas,_,gas_box,gas_n = read_uniform_gravity_fields(snapshot,('uold_1',),group='hydro')
    if (n,gas_n,box,gas_box)!=(512,512,1.,1.):
        raise ValueError('Wrong uniform wave/gas mesh')
    psi = raw[0]+1j*raw[1]
    del raw
    rho = abs(psi)**2
    gas_fraction = .0493017/.315
    wave_fraction = 1-gas_fraction
    wave_mass,gas_mass = float(rho.mean()),float(gas[0].mean())
    if abs(wave_mass/wave_fraction-1)>1.e-6 or abs(gas_mass/gas_fraction-1)>1.e-6 or gas.min()<=0:
        raise ValueError('Parent density or mass failed')
    spectrum = fftn(psi,workers=2)
    power = abs(spectrum)**2
    low = abs(fftfreq(n))<.4
    outer = float(1-power[np.ix_(low,low,low)].sum()/power.sum())
    del power,spectrum
    phase = []
    for axis in range(3):
        neighbour = np.roll(psi,-1,axis=axis)
        jump = abs(np.angle(neighbour*psi.conj()))
        weight = .5*(rho+np.roll(rho,-1,axis=axis))
        phase.append(dict(axis='xyz'[axis],max_principal_jump_rad=float(jump.max()),
                          mass_fraction_above_pi_half=float(weight[jump>=np.pi/2].sum()/weight.sum()),
                          mass_fraction_above_0_9pi=float(weight[jump>=.9*np.pi].sum()/weight.sum())))
        del neighbour,jump,weight
    del psi
    report = dict(a=a,z=1/a-1,steps=steps,clock=clock,mesh=n,gas_mass=gas_mass,wave_mass=wave_mass,
                  wave_outer_nyquist_power_fraction=outer,wave_phase_neighbours=phase,
                  wave_density_max=float(rho.max()),gas_density_min=float(gas.min()),gas_density_max=float(gas.max()),
                  baryon=evolution_spectra(gas[0],source,'ic_deltab',gas_fraction,a),
                  fdm=evolution_spectra(rho,source,'ic_deltac',wave_fraction,a))
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 0,
         float(sys.argv[4]) if len(sys.argv)>4 else 1/96)
