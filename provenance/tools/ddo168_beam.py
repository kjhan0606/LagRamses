"""DDO 168 common-beam H I image in Jy km/s per pixel."""
import re
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.signal import fftconvolve

fwhm = np.sqrt(8*np.log(2))


def match(path, target):
    data, h = fits.getdata(path, header=True)
    data = data.squeeze().astype(float)
    assert h['BUNIT'].strip() == 'JY/B*M/S' and np.isfinite(data).all()
    w = WCS(h).celestial
    cd = w.pixel_scale_matrix*3600
    assert np.allclose(cd, np.diag([-1.5, 1.5]))
    k,cov = kernel(h,cd,target)
    flux = data*abs(np.linalg.det(cd))/(1000*2*np.pi*np.sqrt(np.linalg.det(cov)))
    convolved = fftconvolve(flux, k, mode="same")
    assert abs(convolved.sum()/flux.sum()-1) < 1e-6
    return w, convolved


def kernel(h,cd,target):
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
    return k.reshape(x.shape),cov
