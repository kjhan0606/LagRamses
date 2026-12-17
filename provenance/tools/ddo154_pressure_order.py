"""Development-only finite-window vertical stress test on saved DDO 154 equilibria."""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.ndimage import map_coordinates

from ngc2403_fr02_periodic_boxes import KPC_CM, disc_source, phantom_rhs, poisson
from ngc2403_matched_soliton import nfw_factor, nfw_halo
from rar_ring_projection import G

WINDOWS = {'P': ((5.25, 5.75), (.20, .35)), 'Q': ((2.25, 2.75), (.51, .74))}
Q0 = .20
TOP = 1.50
INCLINATION_DEG = 67.9
COT2 = 1./np.tan(np.deg2rad(INCLINATION_DEG))**2
A0 = 1.2e-8*KPC_CM/1.e10


def fields(path, workers):
    meta = json.loads((path/'equilibrium.json').read_text())
    contract = json.loads((path/'source_contract.json').read_text())
    ds = meta['cell_kpc']
    with np.load(path/'equilibrium_octant.npz') as archive:
        rho = archive['gas_density_msun_kpc3'].astype(float)
        pressure = archive['gas_pressure_msun_kpc3_kms2'].astype(float)
        z = archive['vertical_coordinate_kpc']
    n = len(z)
    np.testing.assert_allclose(z, (np.arange(n)+.5)*ds)
    assert meta['model'] in ('nfw', 'qumond') and rho.shape == pressure.shape == (n, n, n)
    np.testing.assert_allclose(8*ds**3*rho.sum(), meta['total_gas_mass_msun'], rtol=1.e-7)
    stars, gas = (np.loadtxt(path/f'{name}_profile_code.dat', skiprows=1) for name in ('star', 'hi'))
    length = contract['unit_length_cm']/KPC_CM
    rho_unit = contract['unit_density_g_cm3']*KPC_CM**3/1.98847e33
    stellar, masses = disc_source(stars, gas*np.array([1., 0.]), contract, .5, n, dx=ds/length)
    np.testing.assert_allclose(masses[0], meta['stellar_mass_msun'], rtol=1.e-12)
    rhs = G*rho_unit*stellar()+4*np.pi*G*rho
    bar = poisson(rhs.copy(), workers, dx=ds)
    halo = json.loads((path/'comparison.json').read_text())['halos']['sparc_m_l_0p5']
    _, _, scale = nfw_halo(halo)
    r2 = z**2
    radius = np.sqrt(r2[:, None, None]+r2[None, :, None]+r2[None, None, :])
    nfw = -G*halo['dark_mass_in_r200c_msun']*np.log1p(radius/scale)/(nfw_factor(halo['concentration'])*radius)
    nfw_total = bar+nfw
    if meta['model'] == 'qumond':
        phantom_rhs(bar, A0, rhs, dx=ds)
        total = poisson(rhs, workers, dx=ds)
    else:
        total = nfw_total
    return dict(model=meta['model'], rho=rho, pressure=pressure, bar=bar, total=total,
                nfw_total=nfw_total, z=z, ds=ds)


def sample(array, radius, phi, z, ds):
    # The saved solution is a reflected octant of the 3D periodic field.
    x = np.maximum(0., abs(radius[:, None, None]*np.cos(phi)[None, :, None])/ds-.5)
    y = np.maximum(0., abs(radius[:, None, None]*np.sin(phi)[None, :, None])/ds-.5)
    height = z[None, None, :]/ds-.5
    coords = np.broadcast_arrays(x, y, height)
    return map_coordinates(array, np.array(coords), order=1, mode='nearest')


def height_grid(centres, low, high, extra=()):
    points = np.r_[low, centres[(centres > low) & (centres < high)], extra, high]
    return np.unique(points)


def density_log_mean(rho):
    lo, hi = rho[..., :-1], rho[..., 1:]
    if np.any(lo <= 0.) or np.any(hi <= 0.):
        raise ValueError('Nonpositive tracer density in selected window')
    ratio = np.log(hi/lo)
    result = .5*(lo+hi)
    use = abs(ratio) > 1.e-7
    result[use] = (hi[use]-lo[use])/ratio[use]
    return result


def force_integral(rho, potential, logarithmic=False):
    # Integral of rho*dPhi/dz for linearly interpolated potential segments.
    # The two density quadratures measure sensitivity to within-cell variation.
    mean = density_log_mean(rho) if logarithmic else .5*(rho[..., :-1]+rho[..., 1:])
    return np.sum(mean*np.diff(potential, axis=-1), axis=-1)


def column_geometry(interval, nrad, nphi):
    rr, zz = interval
    x, w = leggauss(nrad)
    radius = .5*(rr[1]+rr[0])+.5*(rr[1]-rr[0])*x
    weight = .5*(rr[1]-rr[0])*w*radius
    phi = 2*np.pi*(np.arange(nphi)+.5)/nphi
    return radius, weight, phi, zz


def window(field, interval, nrad, nphi):
    radius, weight, phi, zz = column_geometry(interval, nrad, nphi)
    z = height_grid(field['z'], *zz)
    samples = {name: sample(field[name], radius, phi, z, field['ds'])
               for name in ('rho', 'pressure', 'bar', 'total')}
    rho = samples['rho']
    def radial_sum(value):
        return weight@value
    mass = radial_sum(np.trapz(rho, x=z, axis=-1))
    denominator = radial_sum(np.trapz(rho*z, x=z, axis=-1))
    if min(mass.min(), denominator.min()) <= 0:
        raise ValueError('Empty tracer window or invalid height weight')
    p0, p1 = (radial_sum(samples['pressure'][..., j]) for j in (0, -1))
    pressure_force = p0-p1
    bar = radial_sum(force_integral(rho, samples['bar']))
    total = radial_sum(force_integral(rho, samples['total']))
    bar_log = radial_sum(force_integral(rho, samples['bar'], logarithmic=True))
    total_log = radial_sum(force_integral(rho, samples['total'], logarithmic=True))
    def per_azimuth_mean(value):
        # A common uniform phi marginal is imposed before computing each contrast.
        return float(np.mean(value/denominator))
    return dict(tracer_mass_msun=float(2*np.pi*mass.mean()),
                denominator_msun_kpc=float(2*np.pi*denominator.mean()),
                min_boundary_pressure_difference_fraction=float(np.min(pressure_force/(p0+p1))),
                total_from_pressure=per_azimuth_mean(pressure_force),
                total_from_field=per_azimuth_mean(total), baryonic_from_field=per_azimuth_mean(bar),
                pressure_excess=per_azimuth_mean(pressure_force-bar), field_excess=per_azimuth_mean(total-bar),
                log_density_quadrature_excess=per_azimuth_mean(total_log-bar_log))


def stress_degeneracy(field, interval, nrad, nphi):
    radius, weight, phi, zz = column_geometry(interval, nrad, nphi)
    z = height_grid(field['z'], zz[0], TOP, extra=(zz[1],))
    gas = sample(field['rho'], radius, phi, z, field['ds'])
    base_pressure = sample(field['pressure'], radius, phi, z, field['ds'])
    top_pressure = base_pressure[..., -1]
    mean_rho = density_log_mean(gas)
    within = z <= zz[1]
    gas_mass = np.mean(weight@np.trapz(gas[..., within], x=z[within], axis=-1))
    result = {}
    for name in ('total', 'nfw_total'):
        potential = sample(field[name], radius, phi, z, field['ds'])
        increment = mean_rho*np.diff(potential, axis=-1)
        stress = np.concatenate((top_pressure[..., None]+np.cumsum(increment[..., ::-1], axis=-1)[..., ::-1],
                                 top_pressure[..., None]), axis=-1)
        if stress.min() <= 0. or not np.isfinite(stress).all():
            raise ValueError('Nonpositive stress in the fixed-tracer example')
        mean_sigma2 = np.mean(weight@np.trapz(stress[..., within], x=z[within], axis=-1))/gas_mass
        result[name+'_vertical_dispersion_kms'] = float(np.sqrt(mean_sigma2))
        vertical_ratio = stress/base_pressure
        planar_ratio = 1.-COT2*(vertical_ratio-1.)
        result[name+'_local_LOS_invariant_covariance'] = dict(
            min_planar_variance_ratio=float(planar_ratio[..., within].min()),
            min_vertical_variance_ratio=float(vertical_ratio[..., within].min()),
            max_vertical_variance_ratio=float(vertical_ratio[..., within].max()),
            positive_in_window=bool(np.all(planar_ratio[..., within]>0.)))
    return result


def run(paths, workers):
    rp, zp = WINDOWS['P']; rq, zq = WINDOWS['Q']
    qmin = np.sqrt((zq[1]**2-zp[0]**2)/(rp[0]**2-rq[1]**2))
    if qmin > Q0:
        raise ValueError('Preselected window support fails its halo-order condition')
    results = {}
    for path in paths:
        data = fields(path, workers)
        model = data['model']
        cases = {}
        for nrad, nphi in ((16, 64), (32, 128)):
            measurements = {key: window(data, interval, nrad, nphi) for key, interval in WINDOWS.items()}
            contrast = {name: measurements['P'][name]-measurements['Q'][name]
                        for name in ('pressure_excess', 'field_excess', 'log_density_quadrature_excess')}
            # Opposite uniform fractional stress changes in the disjoint windows
            # cancel the measured contrast while preserving the local LOS covariance.
            amplitude = abs(contrast['pressure_excess'])/sum(
                measurements[key]['total_from_pressure'] for key in WINDOWS)
            shift = dict(fractional_vertical_variance_change=amplitude,
                         direction='erase_positive' if contrast['pressure_excess']>0. else 'raise_to_zero',
                         positive_covariance=bool(amplitude<1 and amplitude*COT2<1),
                         fractional_planar_variance_change=amplitude*COT2)
            cases[f'{nrad}x{nphi}'] = dict(windows=measurements, contrast=contrast,
                                           LOS_invariant_covariance_shift_to_zero=shift)
        result = dict(quadrature=cases)
        if model == 'qumond':
            result['fixed_QUMOND_tracer_stress_example'] = {
                key: stress_degeneracy(data, interval, 32, 128) for key, interval in WINDOWS.items()}
        results[model] = result
    return dict(windows_kpc=WINDOWS, q0=Q0, minimum_axis_ratio=qmin,
                acceleration_per_height_units='(km/s)^2/kpc^2', top_boundary_kpc=TOP,
                inclination_deg=INCLINATION_DEG, cotangent_squared_inclination=COT2,
                results=results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('nfw', type=Path)
    parser.add_argument('qumond', type=Path)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    print(json.dumps(run((args.nfw, args.qumond), args.workers), indent=2, allow_nan=False))
