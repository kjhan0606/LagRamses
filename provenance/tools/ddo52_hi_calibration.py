"""Generate a smooth DDO 52 H I calibration cube with known streaming speeds."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.linalg import toeplitz
from scipy.signal import fftconvolve

from ddo52_hi_refit import (CUBE_FILENAME, MEMBER, PARAM_FILENAME, PUBLISHED_ANGLES,
                            RADII, SYSTEMIC_KMS, line_free_noise)


def spatial_kernel(matrix, beam, bpa, inc, pa, z0):
    # Gaussian vertical distribution projects along the apparent minor axis.
    def axis(angle):
        return np.array([np.sin(angle), np.cos(angle)])
    sky = np.column_stack((axis(bpa), axis(bpa+np.pi/2), axis(pa+np.pi/2)))
    sigma = np.r_[np.array(beam)/np.sqrt(8*np.log(2)), z0*np.sin(inc)]
    basis = np.linalg.solve(matrix, sky*sigma)
    covariance = basis @ basis.T
    limit = int(np.ceil(6*np.sqrt(np.linalg.eigvalsh(covariance).max())))
    y, x = np.mgrid[-limit:limit+1, -limit:limit+1]
    pos = np.stack((x,y))
    kernel = np.exp(-0.5*np.einsum('i...,ij,j...->...', pos, np.linalg.inv(covariance), pos))
    return kernel/kernel.sum()


def emission(table, shape, centre, matrix, beam, bpa, velocity, width, outer_scale):
    np.testing.assert_array_equal(table[:,0], RADII)
    if not np.isfinite(table).all() or np.any(table[:,[2,8,10]] <= 0) or outer_scale <= 0:
        raise ValueError("Invalid calibration curve")
    inc, pa = np.deg2rad(PUBLISHED_ANGLES)
    kernel = spatial_kernel(matrix, beam, np.deg2rad(bpa), inc, pa, 2.00257)
    y, x = np.indices(shape)
    east, north = np.einsum('ij,j...->i...', matrix, [x-centre[0],y-centre[1]])
    major = east*np.sin(pa)+north*np.cos(pa)
    minor = (east*np.cos(pa)-north*np.sin(pa))/np.cos(inc)
    r = np.hypot(major,minor)
    rot = np.interp(r, np.r_[0,RADII], np.r_[0,table[:,2]])
    los = SYSTEMIC_KMS + np.sin(inc)*rot*np.divide(major,r,out=np.zeros_like(r),where=r>0)
    dispersion = np.interp(r,RADII,table[:,8])
    density = np.interp(r,RADII,table[:,10])*np.exp(-np.maximum(r-108,0)/outer_scale)
    density[r>234] = 0
    return render_lines(density, los, dispersion, velocity, width, kernel, beam, inc)


def render_lines(density, los, dispersion, velocity, width, kernel, beam, inc):
    """Convolve one common optically thin emission model for all experiments."""
    shape = density.shape
    # Iorio et al. equations 3 and 4, Jy/beam km/s. No helium in line emission.
    integrated = density*np.prod(beam)/(8794*np.cos(inc))
    cube = np.empty((len(velocity),*shape),dtype='f4')
    for i,(v,dv) in enumerate(zip(velocity,width)):
        # Sample the instrumental Gaussian once, without a second boxcar.
        s = np.hypot(dispersion,0.424*dv)
        plane = integrated*np.exp(-0.5*((v-los)/s)**2)/(np.sqrt(2*np.pi)*s)
        cube[i] = fftconvolve(plane,kernel,mode='same')
    ratio = np.dot(width,cube.sum(axis=(1,2),dtype=float))/integrated.sum()
    np.testing.assert_allclose(ratio,1,rtol=1e-4)
    return cube, float(ratio)


def correlated_noise(template, stats, seed):
    n, ny, nx = template.shape
    power = np.zeros((ny,nx//2+1))
    for i in stats['channels_zero_based']:
        plane = template[i].astype(float)
        if not np.isfinite(plane).all():
            raise ValueError("Nonfinite noise template")
        power += abs(np.fft.rfft2(plane-plane.mean()))**2
    if power.sum() <= 0:
        raise ValueError("No spatial noise power")
    lag = np.zeros(n)
    lag[0] = 1
    for k in range(1,4):
        lag[k] = stats['spectral_noise_correlations'][str(k)]['median']
    chol = np.linalg.cholesky(toeplitz(lag))
    rng = np.random.default_rng(seed)
    samples = np.empty(template.shape,dtype='f4')
    amplitude = np.sqrt(power)
    for i in range(n):
        plane = np.fft.irfft2(np.fft.rfft2(rng.standard_normal((ny,nx)))*amplitude,s=(ny,nx))
        samples[i] = plane/plane.std()
    # Reverse order preserves the unmixed planes for the lower triangular product.
    for i in reversed(range(n)):
        samples[i] = sum(chol[i,j]*samples[j] for j in range(max(0,i-3),i+1))
    return samples*stats['median_channel_rms_jy_beam']


def generate(template, out, archive, seed, scale):
    out = out.resolve()
    out.mkdir()
    meta = json.loads((template/'cube_input.json').read_text())
    velocity = np.asarray(meta['channel_velocity_km_s'])
    with ZipFile(archive) as z, z.open(MEMBER) as stream:
        table = np.loadtxt(stream)
    with fits.open(template/CUBE_FILENAME) as fitsfile:
        h = fitsfile[0].header.copy()
        w = WCS(h)
        edges = w.spectral.pixel_to_world(np.arange(len(velocity)+1)-0.5).to_value('km/s')
        width = abs(np.diff(edges))
        signal, ratio = emission(table,meta['shape'][1:],meta['centre_zero_based'],
                                 w.celestial.pixel_scale_matrix*3600,meta['beam_arcsec'],
                                 meta['beam_pa_deg'],velocity,width,scale)
        noise = correlated_noise(fitsfile[0].data,meta['off_line_noise'],seed)
    meta['calibration'] = dict(seed=seed,outer_scale_arcsec=scale,outer_cutoff_arcsec=234,
        signal_sha256=hashlib.sha256(signal.tobytes()).hexdigest(),
        flux_ratio=ratio,rotation_kms=table[:,2].tolist(),dispersion_kms=table[:,8].tolist(),
        angles_deg=PUBLISHED_ANGLES,noise_diagnostic=line_free_noise(noise,velocity))
    h['OBJECT'] = 'DDO52_MOCK'
    fits.PrimaryHDU(signal+noise,h).writeto(out/CUBE_FILENAME,checksum=True)
    (out/'cube_input.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
    lines = (template/PARAM_FILENAME).read_text().splitlines()
    if 'TWOSTAGE false' not in lines or 'INC 55.1' not in lines or 'PA 6.5' not in lines:
        raise ValueError("Requires published fixed geometry")
    lines[:2] = [f'FITSFILE {out/CUBE_FILENAME}', f'OUTFOLDER {out/"fit"}']
    (out/PARAM_FILENAME).write_text('\n'.join(lines)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('template',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('archive',type=Path)
    parser.add_argument('--seed',type=int,required=True)
    parser.add_argument('--scale',type=float,required=True)
    args = parser.parse_args()
    generate(args.template,args.output,args.archive,args.seed,args.scale)
