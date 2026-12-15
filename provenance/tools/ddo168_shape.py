"""Velocity-free DDO 168 adaptive photometric second moments."""
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import median_filter
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from ddo168_beam import match


def fit(x,y,I,a,q,pa):
    # Fixed centre. A compact elliptical taper goes continuously to zero.
    ok = x*x+y*y < a*a
    x,y,I = x[ok],y[ok],I[ok]
    assert np.isfinite(I).all()
    products = np.array([x*x,x*y,y*y])
    for iteration in range(1,151):
        s,c = np.sin(pa),np.cos(pa)
        w = I*np.maximum(0,1-((s*x+c*y)**2+((c*x-s*y)/q)**2)/a**2)
        xx,xy,yy = products@w
        eig,v = np.linalg.eigh([[xx,xy],[xy,yy]])
        if eig[0]<=0:
            break
        newq = np.sqrt(eig[0]/eig[1])
        newpa = np.arctan2(*v[:,1])%np.pi
        if abs(q-newq)<1e-5 and abs(np.sin(pa-newpa))<1e-5:
            return newq,np.rad2deg(newpa),iteration
        q,pa = newq,newpa
        if q<.15:
            break
    return np.nan,np.nan,iteration


def angle(q,q0):
    if q<q0 or not np.isfinite(q):
        return np.nan
    return np.rad2deg(np.arccos(np.sqrt((q*q-q0*q0)/(1-q0*q0))))


src,out = map(Path,sys.argv[1:])
out.mkdir()
with open('provenance/results/ddo168_light_1755630/products/summary.csv') as f:
    centres = {d['method']:SkyCoord(float(d['ra']),float(d['dec']),unit='deg') for d in csv.DictReader(f)}
assert len(centres)==3
y,x = np.mgrid[-120:121,-120:121]
for deg in (20,115):
    s,c = np.sin(np.deg2rad(deg)),np.cos(np.deg2rad(deg))
    image = np.exp(-.5*((s*x+c*y)**2+((c*x-s*y)/.52)**2)/30**2)
    q,pa,_ = fit(x,y,image,100,1.,0.)
    assert abs(q-.52)<.001 and abs(pa-deg)<.01
    np.testing.assert_allclose(angle(q,0),np.rad2deg(np.arccos(q)))

rows=[]
def measure(name,mode,w,image,radii):
    y,x = np.indices(image.shape)
    for centre,pos in centres.items():
        x0,y0 = w.world_to_pixel(pos)
        e,n = (w.pixel_scale_matrix*3600)@np.array([(x-x0).ravel(),(y-y0).ravel()])
        inside = np.hypot(e,n)<max(radii)
        for a in radii:
            for start in ('round','flat'):
                q,pa,it = fit(e[inside],n[inside],image.ravel()[inside],a,
                              1. if start=='round' else .45,np.pi/2)
                rows.append(dict(tracer=name,mode=mode,centre=centre,a=a,start=start,
                                 iterations=it,q=q,pa=pa,thin=angle(q,0),mid=angle(q,.2),thick=angle(q,.35)))


raw,h = fits.getdata(src/'UGC08320_irac1.fits',header=True)
w = WCS(h).celestial
y,x = np.indices(raw.shape)
x0,y0 = w.world_to_pixel(centres['all'])
r = np.hypot(x-x0,y-y0)*abs(w.pixel_scale_matrix[0,0])*3600
assert np.isfinite(raw[r<136]).all()
for size in (7,15):
    im = median_filter(raw.astype(float),size=size)
    for lo,hi in [(130,145),(145,180)]:
        bg = np.nanmedian(raw[(r>lo)&(r<hi)])
        measure('IRAC',f'{size}px_{lo}',w,im-bg,[80,100,120])
for name in ('NA','R'):
    for beam in (13.5,18.):
        w,im = match(src/f'DDO168_{name}_X0_P_R.FITS',beam)
        measure(name,str(beam),w,im,[120,160,200,260,320])

with (out/'shapes.csv').open('w',newline='') as f:
    writer = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
for tracer,a in sorted(set((d['tracer'],d['a']) for d in rows)):
    sub = [d for d in rows if (d['tracer'],d['a'])==(tracer,a)]
    for col in ('q','pa','thin','mid','thick'):
        values = np.array([d[col] for d in sub])
        values = values[np.isfinite(values)]
        if len(values):
            print(f'{col}={values.min():.4f},{values.max():.4f}({len(values)}/{len(sub)})',end=' ')
    print(tracer,a)
assert len(rows)==192
