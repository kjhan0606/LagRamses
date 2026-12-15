"""Photometric centres from IRAC channel 1, without gas or velocity information."""
import csv
import sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from scipy.ndimage import median_filter, gaussian_filter, map_coordinates
from scipy.optimize import minimize

src, out = map(Path, sys.argv[1:])
out.mkdir()
im, h = fits.getdata(src/'UGC08320_irac1.fits', header=True)
assert h['CHNLNUM'] == 1 and h['BUNIT'] == 'MJy/sr'
w = WCS(h).celestial
p = abs(w.pixel_scale_matrix[0, 0])*3600
assert np.allclose(w.pixel_scale_matrix*3600, np.diag([-p,p]))
refs = SkyCoord([198.6166561,198.6133333], [45.9197619,45.9294444], unit='deg')
xy = np.array(w.world_to_pixel(refs)).T
origin = xy.mean(axis=0)
y, x = np.indices(im.shape)
dx, dy = (x-origin[0])*p, (y-origin[1])*p
radius = np.hypot(dx, dy)
valid = np.isfinite(im)
from scipy.ndimage import distance_transform_edt
dist, idx = distance_transform_edt(~valid, return_indices=True)
with (out/"coverage.csv").open("w") as f:
    print("radius_arcsec,valid_fraction,max_hole_depth_arcsec", file=f)
    for limit in (60,90,120,145,150,165,190,260):
        sel = radius<limit
        print(limit,valid[sel].mean(),dist[sel].max()*p,sep=",",file=f)
assert valid[radius<150].mean()>0.95 and dist[radius<150].max()*p < 6
sky = (radius>145) & (radius<180) & valid
# Fit sector medians to reduce leverage from compact sources.
angle = np.arctan2(dy,dx)
samples = []
for a in range(24):
    sel = sky & (np.floor(24*(angle+np.pi)/(2*np.pi))==a)
    if sel.sum() >= 300:
        samples.append([dx[sel].mean(), dy[sel].mean(), np.median(im[sel])])
assert len(samples) >= 16
u,v,z = np.array(samples).T
design = np.column_stack([np.ones(len(z)), u, v])
coef = np.linalg.lstsq(design,z,rcond=None)[0]
backgrounds = dict(flat=np.median(z), plane=coef[0]+dx*coef[1]+dy*coef[2],
                   inner=np.median(im[valid & (radius>130) & (radius<145)]))
np.savetxt(out/'sky.csv', samples, delimiter=',', header='dx,dy,MJy_sr',comments='')
im = im[tuple(idx)].astype(float)
rows = []
for size in (7,15):
    smooth = gaussian_filter(median_filter(im,size=size), 3/p)
    for bg, model in backgrounds.items():
        image = smooth-model
        for aperture in (60,90,100):
            # Fixed offsets for opposite pairs around each candidate.
            b,a = np.mgrid[-aperture:aperture+1:3,-aperture:aperture+1:3]
            sel = a*a+b*b <= aperture**2
            offsets = np.array([b[sel],a[sel]])/p
            assert np.allclose(offsets, -offsets[:,::-1])
            def asym(d):
                values = map_coordinates(image, offsets+(origin+d/p)[::-1,None], order=1)
                return np.mean(abs(values-values[::-1]))
            trials = [minimize(asym, start, method='Powell', bounds=[(-22,22)]*2,
                               options={'xtol':0.01}) for start in (xy-origin)*p]
            assert all(t.success for t in trials)
            best = min(trials,key=lambda t:t.fun)
            assert abs(best.x).max() < 21.95
            inside = radius <= aperture
            weights = image[inside]
            assert weights.sum()>0
            moment = np.average([dx[inside],dy[inside]], axis=1, weights=weights)
            for method, shift in [('moment',moment), ('rotation',best.x)]:
                pos = origin+shift/p
                c = w.pixel_to_world(*pos)
                assert np.max(abs(np.array(w.world_to_pixel(c))-pos)) < 1e-4
                ds, dl = c.separation(refs).arcsec
                rows.append(dict(method=method, filter_px=size, sky=bg, aperture=aperture,
                                 ra=c.ra.deg, dec=c.dec.deg, sparc_arcsec=ds, little_arcsec=dl,
                                 east=-shift[0], north=shift[1], asym=asym(shift),
                                 starts_sep=np.linalg.norm(trials[0].x-trials[1].x),
                                 sparc_asym=asym((xy[0]-origin)*p), little_asym=asym((xy[1]-origin)*p)))
def write(name, records):
    with (out/name).open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=records[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
write('centres.csv',rows)
summaries = []
for method in ('moment','rotation','all'):
    subset = [r for r in rows if method=='all' or r['method']==method]
    coords = SkyCoord([r['ra'] for r in subset],[r['dec'] for r in subset],unit='deg')
    med = SkyCoord(np.median(coords.ra.deg),np.median(coords.dec.deg),unit='deg')
    ds, dl = med.separation(refs).arcsec
    summaries.append(dict(method=method, ra=med.ra.deg,dec=med.dec.deg,
                          max_spread=med.separation(coords).arcsec.max(),
                          sparc_arcsec=ds,little_arcsec=dl,
                          max_starts_sep=max(r['starts_sep'] for r in subset),
                          nearer_sparc=sum(r['sparc_arcsec']<r['little_arcsec'] for r in subset)))
write('summary.csv',summaries)
