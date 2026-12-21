"""Recover projected rotation from synthetic H I spectra on seven DDO 47 rings."""
import csv
from itertools import product
from pathlib import Path
import sys

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from ddo168_beam import kernel

RADII = np.arange(120, 211, 15)
INC = np.deg2rad(37.4)
PA = np.deg2rad(310.)
CENTRE = SkyCoord("07h41m54.6s", "+16d48m10s")


def disc(x, y, cx, cy, cd):
    e = (x-cx) * cd[0, 0]
    n = (y-cy) * cd[1, 1]
    major = e*np.sin(PA) + n*np.cos(PA)
    minor = (e*np.cos(PA) - n*np.sin(PA)) / np.cos(INC)
    radius = np.hypot(major, minor)
    return radius, major / np.maximum(radius, 1e-20)


def positions(cx, cy, cd):
    theta = np.arange(64) * 2*np.pi / 64
    major = RADII[:, None] * np.cos(theta)
    minor = RADII[:, None] * np.sin(theta) * np.cos(INC)
    x = cx + (major*np.sin(PA) + minor*np.cos(PA))/cd[0, 0]
    y = cy + (major*np.cos(PA) - minor*np.sin(PA))/cd[1, 1]
    return np.rint(x).astype(int), np.rint(y).astype(int)


def restoring_beam(header, cd):
    _, cov = kernel(header, cd, 18.)
    area = 2*np.pi*np.sqrt(np.linalg.det(cov))
    half = int(np.ceil(5*np.sqrt(np.linalg.eigvalsh(cov).max())/abs(cd[0, 0])))
    dy, dx = np.mgrid[-half:half+1, -half:half+1]
    xy = cd @ np.array([dx.ravel(), dy.ravel()])
    r2 = np.sum(xy*np.linalg.solve(cov, xy), axis=0)
    use = r2 < 25
    weights = np.exp(-.5*r2[use])
    return dx.ravel()[use], dy.ravel()[use], weights/weights.sum(), area


def templates(rings):
    with open(rings) as f:
        rows = [row for row in csv.DictReader(f) if
                (row["inc"],row["cells"],row["ml"],row["map"],row["model"],
                 row["fit"],row["grid"]) == ("37.4","512","1.0","R","free","all","161")]
    np.testing.assert_allclose([float(r["r"]) for r in rows],
                               RADII * np.deg2rad(1/3600)*8040)
    return {law:np.array([float(r[key]) for r in rows])*np.sin(INC)
            for law,key in (("qumond","vq"),("core","vh"))}


def signal_moments(template, speed, geom, beam, channels, window):
    cx, cy, cd, x, y = geom
    dx, dy, weights, area = beam
    zero, first = np.zeros_like(x, dtype=float), np.zeros_like(x, dtype=float)
    for i in range(len(RADII)):
        xx = x[i,:,None]+dx
        yy = y[i,:,None]+dy
        rad, cosine = disc(xx, yy, cx, cy, cd)
        los = np.interp(rad, np.r_[0,RADII], np.r_[0,speed]) * cosine
        # Jy km/s per square arcsec times restoring beam area gives Jy km/s per beam.
        flux = template[yy,xx]*area*weights
        for j,v in enumerate(channels):
            density = np.exp(-.5*((v-los)/8.)**2) / (8.*np.sqrt(2*np.pi))
            sj = np.sum(flux*density,axis=1)*window[i,:,j]
            zero[i] += sj
            first[i] += v*sj
    return zero, first


def rotation(moments, cosine):
    # Fit a constant and cos(theta) with integrated intensity weights. The normal
    # equations use moments directly and do not divide by noisy pixel flux.
    flux, first = moments
    f0, f1, f2 = [np.sum(flux*cosine**k,axis=-1) for k in (0,1,2)]
    determinant = f0*f2-f1**2
    if not np.all((f0 > 0) & (determinant > 0)):
        raise ValueError("Indefinite weighted normal equations")
    return (f0*np.sum(first*cosine,axis=-1)-f1*np.sum(first,axis=-1))/determinant


def run(data, rings):
    curves = templates(rings)
    def intensity(tag):
        im, h = fits.getdata(data/f"DDO47_{tag}_X0_P_R.FITS",header=True)
        assert h["BUNIT"].strip()=="JY/B*M/S"
        return im.squeeze(), h

    im, h = intensity("R")
    w = WCS(h).celestial
    cx, cy = w.world_to_pixel(CENTRE)
    cd = w.pixel_scale_matrix*3600
    np.testing.assert_allclose(cd,np.diag([-1.5,1.5]),atol=1e-6)
    template = np.maximum(im,0) / (1000*restoring_beam(h,cd)[3])
    x,y = positions(cx,cy,cd)
    _,cosine = disc(x,y,cx,cy,cd)
    for beam in ("R","NA"):
        mom, hdr = intensity(beam)
        with fits.open(data/"noise_cubes"/f"DDO47_{beam}_ICL001.FITS") as hd:
            ch = hd[0].header
            for k in ("CRPIX1","CRPIX2","CDELT1","CDELT2","CRVAL1","CRVAL2","CROTA2"):
                assert h[k] == hdr[k] == ch[k]
            assert ch["CTYPE3"]=="FELO-HEL" and ch["BUNIT"].strip()=="JY/BEAM"
            channels = (np.arange(ch["NAXIS3"])+1-ch["CRPIX3"])*ch["CDELT3"]/1000
            # Common window for both injections, centred on a prescribed 38 km/s cosine.
            window = abs(channels - 38*cosine[:,:,None]) <= 30
            spectral_weights = window*channels
            noisy = {law:[] for law in curves}
            clean = {}
            for law,speed in curves.items():
                clean[law] = signal_moments(template,speed,(cx,cy,cd,x,y),
                                            restoring_beam(hdr,cd),channels,window)
            reference = {law:rotation(m,cosine) for law,m in clean.items()}
            np.testing.assert_allclose(rotation((clean["core"][0],
                clean["core"][0]*(7+31*cosine)),cosine),31.,atol=1e-11)
            corners = []
            xx,yy = x-x.min(), y-y.min()
            for y0,x0 in product((0,704),repeat=2):
                for oy,ox in product(range(4,320-yy.max()-1,8),
                                     range(4,320-xx.max()-1,8)):
                    sy,sx = y0+oy+yy, x0+ox+xx
                    if np.any(np.nan_to_num(im[sy,sx])!=0) or np.any(np.nan_to_num(mom[sy,sx])!=0):
                        continue
                    noise = hd[0].data[0,:,sy,sx]
                    assert noise.shape == window.shape
                    if not np.isfinite(noise).all() or np.any(noise.std(axis=-1)==0):
                        continue
                    n0 = (noise*window).sum(-1)
                    n1 = (noise*spectral_weights).sum(-1)
                    for law,(flux,first) in clean.items():
                        noisy[law].append(rotation((flux+n0,first+n1),cosine))
                    corners.append(2*(y0>0)+(x0>0))
            corners=np.asarray(corners)
            assert min(np.bincount(corners,minlength=4))>=10
            arrays={"corner":corners,"radius_arcsec":RADII}
            scores=[]
            for law in curves:
                vv=np.array(noisy[law])
                arrays.update({law:vv,law+"_clean":reference[law],law+"_injected":curves[law]})
                for corner in range(4):
                    draws=vv[corners==corner]
                    cov=np.cov(draws.T)
                    np.linalg.cholesky(cov)
                    sd=np.sqrt(cov.diagonal())
                    rho=cov / np.outer(sd,sd)
                    arrays[f"{law}_cov_{corner}"]=cov
                    scores.append(dict(beam=beam,law=law,corner=corner,n=len(draws),
                        median_sigma=np.median(sd),adjacent_rho=np.median(rho.diagonal(1)),
                        clean_bias_max=np.max(abs(reference[law]-curves[law])),
                        mean_noise_bias_max=np.max(abs(draws.mean(0)-reference[law]))))
            np.savez_compressed(f"{beam}.npz",**arrays)
            yield from scores


if __name__=="__main__":
    rows=list(run(Path(sys.argv[1]),Path(sys.argv[2])))
    with open("summary.csv","x") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
