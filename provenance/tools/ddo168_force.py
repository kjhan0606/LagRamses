"""Compare H I forces from two independent weightings of the same galaxy."""
import csv
import re
import sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from scipy.signal import fftconvolve

src, out = map(Path, sys.argv[1:3])
out.mkdir()
radii = np.array([1.24, 2.06, 2.89])
scale = 4250 * np.deg2rad(1/3600)
centres = dict(sparc=(198.6166561, 45.9197619), little=(198.6133333, 45.9294444))
literature = sys.argv[4:] == ['--geometry']
angles = range(0,180,5)
inclinations = (57,63,69)
if len(sys.argv) >= 4:
    with Path(sys.argv[3]).open() as stream:
        light = list(csv.DictReader(stream))
    assert len(light) == 36
    centres = {}
    for method in ('moment','rotation'):
        xy = np.array([[float(d['ra']),float(d['dec'])] for d in light if d['method']==method])
        assert xy.shape == (18,2)
        centres[method] = tuple(np.median(xy, axis=0))
    for key in ('east','north'):
        for which, pick in [('min',min), ('max',max)]:
            point = pick(light,key=lambda d:float(d[key]))
            centres[key+'_'+which] = (float(point['ra']),float(point['dec']))
    if literature:
        # Johnson et al. 2015, Table 1. PA modulo 180 for a ring average.
        angles = (89.7,95.5,101.3)
        inclinations = (46.5,63)
        coord = SkyCoord('13h14m27.3s', '+45d55m37.3s')
        centres = dict(moment=centres['moment'], rotation=centres['rotation'],
                       hi=(coord.ra.deg, coord.dec.deg))
    with (out/'positions.csv').open('w') as stream:
        print('label,ra,dec',file=stream)
        for name, coord in centres.items():
            print(name,*coord,sep=',',file=stream)
G = 4.30091e-6  # kpc (km/s)^2 / solar mass
mass_factor = 235600 * 4.25**2  # HI only
fwhm = np.sqrt(8*np.log(2))


def match(path, target):
    data, h = fits.getdata(path, header=True)
    data = data.squeeze().astype(float)
    assert h['BUNIT'].strip() == 'JY/B*M/S' and np.isfinite(data).all()
    w = WCS(h).celestial
    cd = w.pixel_scale_matrix*3600
    assert np.allclose(cd, np.diag([-1.5, 1.5]))
    hits = re.findall(r'CLEAN BMAJ=\s*(\S+) BMIN=\s*(\S+) BPA=\s*(\S+)', str(h['HISTORY']))
    a, b, pa = map(float, hits[-1])
    t = np.deg2rad(pa)
    axes = np.array([[np.sin(t), np.cos(t)], [np.cos(t), -np.sin(t)]])
    cov = axes @ np.diag((3600*np.array([a, b])/fwhm)**2) @ axes.T
    kernel_cov = np.eye(2)*(target/fwhm)**2-cov
    assert np.linalg.eigvalsh(kernel_cov).min() > 0
    y, x = np.mgrid[-36:37, -36:37]
    xy = cd @ np.array([x.ravel(), y.ravel()])
    k = np.exp(-0.5*(xy*np.linalg.solve(kernel_cov, xy)).sum(axis=0))
    k /= k.sum()
    assert np.max(abs((xy*k) @ xy.T-kernel_cov)) < 1e-5
    flux = data*abs(np.linalg.det(cd))/(1000*2*np.pi*np.sqrt(np.linalg.det(cov)))
    convolved = fftconvolve(flux, k.reshape(x.shape), mode='same')
    assert abs(convolved.sum()/flux.sum()-1) < 1e-6
    return w, convolved


def radial_kernel(eps, step, n):
    # Inward acceleration averaged around the target circle per source mass.
    grid = np.arange(0, 25+step, step)
    c = np.cos(2*np.pi*np.arange(n)/n)
    result = []
    for r in radii:
        def part(s):
            d2 = r*r+s*s-2*r*s*c+eps**2
            return G*((r-s*c)/d2**1.5).mean(axis=1)
        result.append(np.concatenate([part(s[:, None]) for s in np.array_split(grid, 64)]))
    return grid, np.array(result)


kernels = {}
for eps in (0.15, 0.30):
    grid, kernel = radial_kernel(eps, 0.002, 512)
    fine, check = radial_kernel(eps, 0.001, 1024)
    error = abs(np.interp(fine, grid, kernel[0])-check[0]).max()
    for coarse, ref in zip(kernel, check):
        error = max(error, abs(np.interp(fine, grid, coarse)-ref).max())
    assert error < 1e-9
    kernels[eps] = (fine, check, error)

rows = []
for target in (13.5, 16.0):
    w, na = match(src/'DDO168_NA_X0_P_R.FITS', target)
    other, robust = match(src/'DDO168_R_X0_P_R.FITS', target)
    assert w.wcs.compare(other.wcs) and na.shape == robust.shape
    for label, coord in centres.items():
        x0, y0 = w.world_to_pixel(SkyCoord(*coord, unit='deg'))
        y, x = np.indices(na.shape)
        east, north = w.pixel_scale_matrix @ np.array([(x-x0).ravel(), (y-y0).ravel()])*3600
        for aperture in (240, 360):
            sel = np.hypot(east, north) <= aperture
            flux = np.stack([na.ravel()[sel], robust.ravel()[sel]])
            total = flux.sum(axis=1)
            for pa in angles:
                a = np.deg2rad(pa)
                major = (east[sel]*np.sin(a)+north[sel]*np.cos(a))*scale
                minor = (east[sel]*np.cos(a)-north[sel]*np.sin(a))*scale
                for inc in inclinations:
                    s = np.hypot(major, minor/np.cos(np.deg2rad(inc)))
                    for eps, (grid, kernel, err) in kernels.items():
                        assert s.max() < grid[-1]
                        ix = s*1000
                        lo = ix.astype(int)
                        frac = ix-lo
                        weights = np.array([np.bincount(lo, m*(1-frac), len(grid))+
                                            np.bincount(lo+1, m*frac, len(grid)) for m in flux])
                        acc = mass_factor*weights @ kernel.T
                        assert np.allclose(weights.sum(axis=1), total)
                        diff = acc[1]*total[0]/total[1]-acc[0]
                        for j, r in enumerate(radii):
                            rows.append(dict(beam=target, centre=label, aperture=aperture, pa=pa,
                                             inc=inc, eps=eps, r=r, na_flux=total[0], robust_flux=total[1],
                                             na_g=acc[0,j], robust_g=acc[1,j], normalized_delta=diff[j],
                                             kernel_check=err*mass_factor*abs(flux).sum(axis=1).max()))

def write(name, data):
    with (out/name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=data[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)

assert len(rows) == 2*len(centres)*2*len(angles)*len(inclinations)*2*3
write('forces.csv', rows)
summary = []
for label in centres:
    for r in radii:
        subset = [d for d in rows if d['centre']==label and d['r']==r]
        g = np.array([d['na_g'] for d in subset])
        delta = np.array([d['normalized_delta'] for d in subset])
        summary.append(dict(centre=label, radius=r, min_g=g.min(), max_g=g.max(),
                            min_delta=delta.min(), max_delta=delta.max(),
                            positive_count=int((delta>0).sum()), count=len(delta),
                            max_kernel_check=max(d['kernel_check'] for d in subset)))
write('summary.csv', summary)
