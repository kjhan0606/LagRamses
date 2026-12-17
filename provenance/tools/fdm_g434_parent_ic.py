"""Stage a Group 434 pure-FDM parent at z=99 with the archived CDM phase and normalization."""
import json
from pathlib import Path
import sys

import camb
from camb.dark_matter import FuzzyDM
import numpy as np
from scipy.fft import irfftn, rfftn

from paired_parent_ic import store
from qumond_g434_zoom_ic import logged_value
from qumond_noise_replay import noise, prediction
from qumond_parent_spectra import BOX, EDGES, N, correlations, lattice, spline

H = .6736
OMEGA_B = .0493017
OMEGA_M = .315
REDSHIFT = 99
MASS = 1.e-22
FIELDS = ('delta_baryon', 'delta_fdm', 'v_newtonian_baryon', 'v_newtonian_fdm')


def transfer(sampling, tolerance):
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=100*H, ombh2=OMEGA_B*H**2,
                       omch2=(OMEGA_M-OMEGA_B)*H**2, mnu=0,
                       num_massive_neutrinos=0, nnu=3.046)
    pars.InitPower.set_params(As=2.1e-9, ns=.965)
    pars.WantCls = False
    pars.Accuracy.IntTolBoost = tolerance
    pars.set_matter_power(redshifts=[REDSHIFT], kmax=42.,
                          k_per_logint=sampling, nonlinear=False)
    fluid = FuzzyDM()
    fluid.set_params(m_axion=MASS, f_axion=1.)
    pars.DarkMatter = fluid
    result = camb.get_transfer_functions(pars)
    table = result.get_matter_transfer_data()
    values = np.column_stack([table.q/H, *(table.transfer_z(name, 0) for name in FIELDS)])
    total = table.transfer_z('delta_tot', 0).astype(float)
    expected = (OMEGA_B*values[:, 1] + (OMEGA_M-OMEGA_B)*values[:, 2])/OMEGA_M
    np.testing.assert_allclose(total, expected, rtol=2e-6, atol=1e-5)
    if not np.isfinite(values).all() or np.any(np.diff(values[:, 0]) <= 0):
        raise ValueError('Invalid signed transfer data')
    return values, result.hubble_parameter(REDSHIFT)


def shell_error(coarse, fine, k, white, weights, pnorm, ns, hubble):
    amplitude = white*np.sqrt(pnorm*(2*np.pi/BOX)**3*k**ns)
    errors = {}
    for column, name in enumerate(FIELDS, start=1):
        factor = hubble/(1+REDSHIFT)/H/k if name.startswith('v_') else 1.
        first = amplitude*factor*spline(coarse, column, k)
        second = amplitude*factor*spline(fine, column, k)
        errors[name] = correlations(first, second, weights)
        errors[name]['bands'] = [dict(k_h_Mpc=[lo, hi], **correlations(
            first[(k>=lo)&(k<hi)], second[(k>=lo)&(k<hi)], weights[(k>=lo)&(k<hi)]))
            for lo,hi in zip(EDGES,EDGES[1:])]
    return errors


def stage(folder, coeff, mask, weights, name):
    grid = np.zeros(mask.shape, complex)
    grid[mask] = coeff
    cube = irfftn(grid, s=(N,)*3, norm='forward', workers=1)
    if name.startswith('ic_delta') and cube.min() <= -1:
        raise ValueError(f'Nonpositive density in {name}')
    path = folder/name
    statistics = store(path, cube, OMEGA_M, scale_factor=1/(1+REDSHIFT))
    # store() reads back and validates precisely the float32 values on disk.
    replay = rfftn(cube.astype('<f4'), workers=1)[mask]/N**3
    statistics['replay'] = correlations(replay, coeff, weights)
    if statistics['replay']['residual_over_second_rms'] > 3.e-6:
        raise ValueError(f'Field replay failed for {name}')
    return statistics


def main(reference):
    log = reference/'g434/music.conf_log.txt'
    pnorm, ns = (logged_value(log, value) for value in ('pnorm', 'nspec'))
    if pnorm <= 0 or ns != .965:
        raise ValueError('Unexpected reference primordial normalization')
    mask, wave, k, weights = lattice(N, BOX)
    white = noise(reference/'g434/wnoise_0008.bin', mask, N)
    if int(weights.sum()) != (N-1)**3-1:
        raise ValueError('Incomplete phase support')
    coarse, hubble = transfer(200, 1.)
    np.save('transfer_coarse.npy', coarse)
    print('COARSE_FDM_TRANSFER_COMPLETE', flush=True)
    fine, fine_hubble = transfer(400, 1.2)
    np.save('transfer_fine.npy', fine)
    np.testing.assert_allclose(hubble, fine_hubble, rtol=1e-9)
    errors = shell_error(coarse, fine, k, white, weights, pnorm, ns, fine_hubble)
    report = dict(mesh=N, box_Mpc_h=BOX, z=REDSHIFT, omega_b=OMEGA_B,
                  omega_m=OMEGA_M, H0=100*H, H_km_s_Mpc=fine_hubble,
                  axion_mass_eV=MASS, primordial_pnorm=pnorm, ns=ns,
                  density_convention='synchronous', velocity_convention='Newtonian',
                  dc_nyquist='excluded', transfer_fields=FIELDS,
                  transfer_comparison=errors, k_h_Mpc=[float(k.min()),float(k.max())])
    Path('transfer_comparison.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    if max(item['residual_over_second_rms'] for item in errors.values()) > 0.01:
        raise ValueError('FDM transfer sampling or integration failed 1% realized RMS gate')
    print('FDM_TRANSFER_CONVERGENCE_CHECKED', flush=True)
    folder = Path('ic')
    folder.mkdir()
    fields = {}
    vfact = fine_hubble/(1+REDSHIFT)/H
    for label, density, velocity in (('b',1,3),('c',2,4)):
        for name, coefficients in prediction(white,k,wave,spline(fine,density,k),
                                                spline(fine,velocity,k),pnorm,ns,vfact,BOX):
            name = name.replace('deltab','delta'+label).replace('velb','vel'+label)
            fields[name] = stage(folder,coefficients,mask,weights,name)
    amplitude = white*np.sqrt(pnorm*(2*np.pi/BOX)**3*k**ns)
    baryon = spline(fine,1,k)
    dark = spline(fine,2,k)
    total = (OMEGA_B*baryon+(OMEGA_M-OMEGA_B)*dark)/OMEGA_M
    fields['ic_delta'] = stage(folder,amplitude*total,mask,weights,'ic_delta')
    lcdm = np.loadtxt(reference/'200/transfer_z99.dat')
    comparison = {}
    for name,fdm,col in (('baryon',baryon,2),('dark',dark,1),('total',total,6)):
        standard = amplitude*spline(lcdm,col,k)
        fuzzy = amplitude*fdm
        comparison[name] = [dict(k_h_Mpc=[lo,hi],**correlations(
            fuzzy[(k>=lo)&(k<hi)], standard[(k>=lo)&(k<hi)], weights[(k>=lo)&(k<hi)]))
            for lo,hi in zip(EDGES,EDGES[1:])]
    report['fdm_vs_lcdm_density'] = comparison
    zero = np.zeros((N,)*3,dtype=np.float32)
    for axis in 'xyz':
        name = 'ic_posc'+axis
        fields[name] = store(folder/name,zero,OMEGA_M,scale_factor=1/(1+REDSHIFT))
    # hbar/m expressed in kpc km/s; phase increment along a physical cell.
    dx_kpc = 1000*BOX/H/N/(1+REDSHIFT)
    hbar_over_mass = 19.171
    phase_bounds = {axis: dx_kpc/hbar_over_mass*max(abs(fields['ic_velc'+axis][key]) for key in ('min','max'))
                    for axis in 'xyz'}
    report.update(fields=fields, maximum_phase_increment_estimate_rad=phase_bounds)
    Path('initial_conditions.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print('FDM_GROUP434_COMMON_PHASE_IC_COMPLETE', flush=True)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
