"""Paired H I sensitivity experiments on fixed QUMOND and local-vector and spherical NFW controls."""
import csv
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from ddo52_fixed_field import (AZIMUTH_SELECTIONS, M_PER_KPC, PRIMARY, REDUCTIONS,
                               azimuthal_medians, contrast, sha256)
from ddo52_hi_calibration import render_lines, spatial_kernel
from ddo52_hi_refit import PUBLISHED_ANGLES, SYSTEMIC_KMS, RADII

from ddo52_vector_response import local_projection
from ddo52_sector_recovery import projected_curvature, sectors

MODELS = ("qumond", "nfw_plus_baryons", "local_vector")
ARCHIVE = Path(__file__).resolve().parents[1]/'results/ddo52_outer_1746240/products'
RINGS = np.arange(1, 53)*4.5


def load_fields(weighting):
    if weighting not in REDUCTIONS:
        raise ValueError('Unknown mass map')
    for name, digest in (
        ('forces.npz', '56b4f10707359d82dd2486e389eedad18c9c1498ea203ef31d093d6024af595d'),
        ('profiles.csv', '5e05f9b28b03443afec80002078db76e9f58b49faf477c6c89ccbc0b58c1fd87'),
    ):
        if sha256(ARCHIVE/name) != digest:
            raise ValueError(f'Unexpected 1746240 input {name}')
    with np.load(ARCHIVE/'forces.npz', allow_pickle=False) as data:
        np.testing.assert_array_equal(data['angle_arcsec'], RINGS)
        np.testing.assert_allclose(data['azimuth_rad'], np.arange(64)*2*np.pi/64)
        radii = data['radius_kpc']
        baryons = data[f'{weighting}_newtonian_inward_m_s2']
        tangent = data[f"{weighting}_newtonian_tangent_m_s2"]
        qumond = data[f'{weighting}_qumond_inward_m_s2']
    with (ARCHIVE/'profiles.csv').open() as stream:
        rows = [r for r in csv.DictReader(stream) if r['weighting'] == weighting]
    def profile(model):
        selected = [r for r in rows if r['model'] == model]
        np.testing.assert_array_equal([float(r['angle_arcsec']) for r in selected], RINGS)
        np.testing.assert_allclose([float(r['radius_kpc']) for r in selected], radii)
        return np.array([float(r['g_radial_m_s2']) for r in selected])
    halo = profile('nfw_plus_baryons') - profile('newtonian')
    if not np.all(halo > 0):
        raise ValueError('Nonpositive spherical halo acceleration')
    fields = dict(qumond=qumond, nfw_plus_baryons=baryons+halo[:,None])
    for name, values in fields.items():
        np.testing.assert_allclose(np.median(values,axis=1), profile(name), rtol=1e-11, atol=0)
    fields['local_vector'] = local_projection(baryons, tangent)
    reference = ARCHIVE.parents[1]/'ddo52_vector_1746290/curvature.csv'
    if sha256(reference) != '279d2f57800402017052548078f0099c4b1aa35f6bb0cde15c158ea9008bb0f4':
        raise ValueError('Unexpected 1746290 baseline')
    with reference.open() as stream:
        checks = {r['selection']:r for r in csv.DictReader(stream) if r['weighting']==weighting}
    primary = np.isin(RINGS, PRIMARY)
    for model,column in [('local_vector','vector_dex'), ('qumond','field_dex')]:
        medians = azimuthal_medians(fields[model][primary])
        for side, curve in zip(AZIMUTH_SELECTIONS,medians,strict=True):
            np.testing.assert_allclose(contrast(RINGS[primary],curve),float(checks[side][column]),
                                       rtol=0,atol=1e-11)
    return radii, fields


def smooth_field(radii):
    """Constant radial acceleration, normalized to Vcirc(108 arcsec) = 40 km/s."""
    if radii.shape != RINGS.shape or not np.all(np.isfinite(radii) & (radii > 0)):
        raise ValueError("Invalid null radii")
    np.testing.assert_allclose(radii/RINGS, radii[0]/RINGS[0], rtol=1e-10, atol=0)
    g = 40.**2 * 1e6 / (radii[RINGS == 108].item() * M_PER_KPC)
    return np.full((len(radii), 64), g)


def tracer(radius, sigma, scale, core):
    """Smooth cored exponential tracer and minus sigma² d ln Sigma / d ln R."""
    if not np.all(np.isfinite([sigma, scale, core])) or min(sigma, scale, core) <= 0:
        raise ValueError('Invalid tracer parameters')
    t = radius/scale
    log_den = np.logaddexp(np.log(core), t)
    return 3.2*(core+1)*np.exp(-log_den), sigma**2*t*np.exp(t-log_den)


def responding_field(field, response):
    median = np.median(field, axis=1, keepdims=True)
    return median + response*(field-median)


def streams(radii, field, drift, response):
    """Local radial balance sensitivity. No orbit solution is implied."""
    if not 0 <= response <= 1 or field.shape != (len(RINGS),64):
        raise ValueError('Invalid azimuthal response or force dimensions')
    if radii.shape != RINGS.shape or drift.shape != RINGS.shape or not np.all(np.diff(radii)>0):
        raise ValueError('Invalid radial grid')
    g = responding_field(field, response)
    v2 = g*radii[:,None]*M_PER_KPC/1e6 - drift[:,None]
    if not np.all(np.isfinite(v2) & (v2 > 0)):
        raise ValueError('No positive streaming solution. Do not clip failed sectors.')
    return np.sqrt(v2)


def project(speed, radius, phi, inc, radial_kms):
    # Add a zero-speed centre and wrap the azimuth axis before interpolation.
    if np.any(radius < 0) or np.any(radius > RINGS[-1]):
        raise ValueError('Emission outside the available force samples')
    grid = np.pad(speed, ((1,0),(0,0)))
    grid = np.column_stack([grid,grid[:,0]])
    coords = [radius/RINGS[0], np.mod(phi,2*np.pi)*speed.shape[1]/(2*np.pi)]
    vphi = map_coordinates(grid, coords, order=1, mode='nearest')
    vr = radial_kms*np.minimum(radius/36,1)
    return SYSTEMIC_KMS + np.sin(inc)*(vphi*np.cos(phi)+vr*np.sin(phi))


def ring_inputs(v, radial_kms):
    """Deprojected harmonics of the exact injected velocity on the fitter's rings."""
    indices = np.searchsorted(RINGS, RADII)
    np.testing.assert_array_equal(RINGS[indices], RADII)
    phi = 2*np.pi*np.arange(64)/64
    speeds = v[indices]
    vr = radial_kms*np.minimum(RADII/36.,1.)
    projected = speeds*np.cos(phi)+vr[:,None]*np.sin(phi)
    if speeds.shape != (len(RADII),64) or not np.isfinite(projected).all():
        raise ValueError("Invalid injected velocities")
    harmonics = {}
    for order in (1,3):
        for label, func in (("c",np.cos),("s",np.sin)):
            harmonics[f"{label}{order}_kms"] = (2*np.mean(projected*func(order*phi),axis=1)).tolist()
    return dict(radius_arcsec=RADII.tolist(), root_median_v2_kms=np.sqrt(
        np.median(speeds**2,axis=1)).tolist(), **harmonics)


def paired_signals(radii, fields, meta, matrix, width, noise, *, response, radial_kms,
                   sigma=8., scale=77., core=1.2, cutoff=234.):
    """Generate all cubes with the same tracer, projection and noise realization."""
    if set(fields) not in (set(MODELS), set(MODELS) | {"smooth_null"}) or not 108 < cutoff <= RINGS[-1]:
        raise ValueError('Expected three fields with optional null covering the outer disc')
    shape = tuple(meta['shape'])
    velocity = np.asarray(meta['channel_velocity_km_s'])
    if noise.shape != shape or len(velocity) != shape[0] or not np.isfinite(noise).all():
        raise ValueError('Invalid paired noise')
    inc, pa = np.deg2rad(PUBLISHED_ANGLES)
    beam = meta['beam_arcsec']
    kernel = spatial_kernel(matrix, beam, np.deg2rad(meta['beam_pa_deg']), inc, pa, 2.00257)
    y, x = np.indices(shape[1:])
    cx, cy = meta['centre_zero_based']
    east, north = np.einsum('ij,j...->i...', matrix, [x-cx,y-cy])
    major = east*np.sin(pa)+north*np.cos(pa)
    minor = (east*np.cos(pa)-north*np.sin(pa))/np.cos(inc)
    radius, phi = np.hypot(major,minor), np.arctan2(minor,major)
    cosine = np.divide(major, radius, out=np.zeros_like(radius), where=radius>0)
    inside = radius <= cutoff
    density, _ = tracer(radius,sigma,scale,core)
    density[~inside] = 0
    _, drift = tracer(RINGS,sigma,scale,core)
    primary = np.isin(RINGS,PRIMARY)
    for name, field in fields.items():
        v = streams(radii,field,drift,response)
        los = np.full_like(radius,SYSTEMIC_KMS)
        los[inside] = project(v,radius[inside],phi[inside],inc,radial_kms)
        signal, ratio = render_lines(density,los,sigma,velocity,width,kernel,beam,inc)
        circular = np.full_like(radius, SYSTEMIC_KMS)
        circular[inside] = project(v, radius[inside], phi[inside], inc, 0.)
        clean = sectors(radius, cosine, inc, velocity, width, None, signal)
        truth = dict(flux_ratio=ratio, ring_inputs=ring_inputs(v, radial_kms),
                     aperture_dex=projected_curvature(radius, cosine, inc, density, circular),
                     projected_dex=projected_curvature(radius, cosine, inc, density, los),
                     noiseless_dex={k: row['window_dex'] for k, row in clean.items()})
        for key, values in [('force',field), ('response',responding_field(field, response)),
                            ('streaming',v**2/radii[:,None])]:
            truth[key+'_dex'] = dict(zip(AZIMUTH_SELECTIONS,
                [contrast(RINGS[primary], a[primary]) for a in azimuthal_medians(values)]))
        yield name, signal+noise, truth


def generate_pair(template, output, weighting, seed, response, radial_kms, cutoff, *, smooth_null=False):
    """Prepare paired fits. Never pass observed rotation speeds to the generator."""
    import json
    from hashlib import sha256 as digest
    from astropy.io import fits
    from astropy.wcs import WCS
    from ddo52_hi_calibration import correlated_noise
    from ddo52_hi_refit import CUBE_FILENAME, PARAM_FILENAME

    output = output.resolve()
    output.mkdir()
    radii, fields = load_fields(weighting)
    if smooth_null:
        fields["smooth_null"] = smooth_field(radii)
    meta = json.loads((template/'cube_input.json').read_text())
    lines = (template/PARAM_FILENAME).read_text().splitlines()
    if not {'TWOSTAGE false', 'INC 55.1', 'PA 6.5', 'MASK SMOOTH', 'BLANKCUT 2.5'} <= set(lines):
        raise ValueError('Unexpected fit configuration')
    with fits.open(template/CUBE_FILENAME) as hdus:
        header = hdus[0].header.copy()
        wcs = WCS(header)
        channels = np.arange(meta['shape'][0])
        np.testing.assert_allclose(wcs.spectral.pixel_to_world(channels).to_value('km/s'),
                                   meta['channel_velocity_km_s'], rtol=0, atol=1e-6)
        edges = wcs.spectral.pixel_to_world(np.arange(len(channels)+1)-0.5).to_value('km/s')
        noise = correlated_noise(hdus[0].data,meta['off_line_noise'],seed)
    common = dict(weighting=weighting,seed=seed,noise_sha256=digest(noise.tobytes()).hexdigest(),
                  response=response,radial_kms=radial_kms,cutoff_arcsec=cutoff,
                  sigma_kms=8.,scale_arcsec=77.,core=1.2,angles_deg=PUBLISHED_ANGLES)
    pairs = paired_signals(radii,fields,meta,wcs.celestial.pixel_scale_matrix*3600,
                           np.abs(np.diff(edges)),noise,response=response,
                           radial_kms=radial_kms,cutoff=cutoff)
    for name, cube, truth in pairs:
        folder = output/name
        folder.mkdir()
        header['OBJECT'] = 'DDO52_MOCK'
        fits.PrimaryHDU(cube,header).writeto(folder/CUBE_FILENAME,checksum=True)
        params = [f'FITSFILE {folder/CUBE_FILENAME}', f'OUTFOLDER {folder/"fit"}', *lines[2:]]
        (folder/PARAM_FILENAME).write_text('\n'.join(params)+'\n')
        record = dict(meta, injection=dict(common,model=name,**truth))
        (folder/'cube_input.json').write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('template',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--weighting',choices=REDUCTIONS,required=True)
    parser.add_argument('--seed',type=int,required=True)
    parser.add_argument('--response',type=float,required=True)
    parser.add_argument('--radial-kms',type=float,required=True)
    parser.add_argument('--cutoff',type=float,required=True)
    parser.add_argument("--smooth-null", action="store_true")
    args = parser.parse_args()
    generate_pair(args.template,args.output,args.weighting,args.seed,args.response,
                  args.radial_kms,args.cutoff,smooth_null=args.smooth_null)
