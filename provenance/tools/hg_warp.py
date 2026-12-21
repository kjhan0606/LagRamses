"""Fit projected axisymmetric H I rings to each half of the NGC 4244 intensity map."""
import csv
import hashlib
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import label, map_coordinates
from scipy.optimize import nnls
from scipy.signal import fftconvolve

def records(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))

row = next(r for r in records('screen.csv') if r['name']=='NGC4244')
star = next(r for r in records('catalog.csv') if r['object']==row['s4g'])
centre = SkyCoord(float(star['ra'])*u.deg,float(star['dec'])*u.deg)
path = Path('/home/kjhan/BackUP/rar/data/halogas/dr1v2/NGC4244-HR_coldens.fits')
assert hashlib.sha256(path.read_bytes()).hexdigest() == dict(s.split()[::-1] for s in Path('maps.sha256').read_text().splitlines())[path.name]
img, hdr = fits.getdata(path,header=True)
# Fit the same positive connected emission used for the strip measurements.
img = np.asarray(img,dtype=np.float64)
valid = np.isfinite(img) & (img>0)
components, _ = label(valid)
flux = np.bincount(components[valid],weights=img[valid])
target = components == np.argmax(flux)
img = np.where(target,img/img[target].max(),0.0)
np.seterr(over='raise',invalid='raise',divide='raise')
pa = np.deg2rad(float(row['pa']))
radius95 = float(row['r95'])
phi = 2*np.pi*(np.arange(1024)+0.5)/1024
cphi,sphi = np.cos(phi),np.sin(phi)
rot = np.deg2rad(hdr['BPA']) - pa
U = np.array([[np.cos(rot),-np.sin(rot)], [np.sin(rot),np.cos(rot)]])
sigmas = 3600*np.array([hdr['BMAJ'],hdr['BMIN']])/np.sqrt(8*np.log(2))
beam = (U * sigmas**2) @ U.T

def templates(x, y, pixel, edges, incl, warp, height):
    # Integrate each annulus with equal-area radial quadrature and uniform azimuth.
    # A linear change in inclination begins at half the catalogue map radius.
    xx = x[0] - pixel/2
    yy = y[0] - pixel/2
    kernel_xy = np.arange(-np.ceil(5*np.sqrt(beam.diagonal().max()+height**2)/pixel),
                           np.ceil(5*np.sqrt(beam.diagonal().max()+height**2)/pixel)+1)*pixel
    dx,dy = np.meshgrid(kernel_xy,kernel_xy)
    xy = np.stack((dx,dy),axis=-1)
    maps = []
    for lo,hi in zip(edges[:-1],edges[1:]):
        radii = np.sqrt(lo**2+(hi**2-lo**2)*(np.arange(16)+0.5)/16)
        tilt = np.deg2rad(incl + warp*np.clip(2*radii/radius95-1,0,1))
        major = radii[:,None]*cphi
        minor = (radii*np.cos(tilt))[:,None]*sphi
        ix = np.floor((major-xx)/pixel).astype(int)
        iy = np.floor((minor-yy)/pixel).astype(int)
        inside = (ix>=0)&(iy>=0)&(ix<len(x))&(iy<len(y))
        counts = np.bincount((iy[inside]*len(x)+ix[inside]), minlength=len(x)*len(y))
        cov = beam.copy()
        cov[1,1] += (height*np.sin(tilt).mean())**2
        ex = np.einsum('...i,ij,...j->...',xy,np.linalg.inv(cov),xy)
        kernel = np.exp(-ex/2)
        plane = fftconvolve(counts.reshape(len(y),len(x)),kernel/kernel.sum(),mode='same')
        maps.append(plane)
    return np.stack(maps,axis=-1)

output = []
for pixel, rings in ((8,18),(6,24)):
    x = np.arange(-int(1000/pixel),int(1000/pixel)+1)*pixel
    y = np.arange(-int(320/pixel),int(320/pixel)+1)*pixel
    X,Y = np.meshgrid(x,y)
    sky = SkyCoord((X*np.sin(pa)+Y*np.cos(pa))*u.arcsec,
                   (X*np.cos(pa)-Y*np.sin(pa))*u.arcsec,frame=centre.skyoffset_frame())
    px,py = WCS(hdr).celestial.world_to_pixel(sky)
    assert px.min()>=0 and py.min()>=0 and px.max()<img.shape[1]-1 and py.max()<img.shape[0]-1
    obs = map_coordinates(img, [py,px], order=1)
    region = (abs(X)<=0.95*radius95)&(abs(X)>25)&(abs(Y)<=120)
    edges = np.linspace(0,1.32*radius95,rings+1)
    for incl in (78,82,86,90):
        for warp in (-8,0,8):
            if incl+warp>90:
                continue
            for height in (0,8,16,24):
                model = templates(x,y,pixel,edges,incl,warp,height)
                for sign in (-1,1):
                    train = region&(sign*X>0)
                    test = region&(sign*X<0)
                    A,b = model[train],obs[train]
                    amplitudes,res = nnls(A,b,maxiter=10*rings)
                    pred = model[test] @ amplitudes
                    assert np.all(np.isfinite(pred)) and np.linalg.norm(obs[test])>0
                    assert np.isfinite(res) and res>0
                    output.append(dict(pixel=pixel,rings=rings,train_side=sign,inner_i=incl,
                                       outer_minus_inner_i=warp,gaussian_z_sigma_arcsec=height,
                                       train_error=res/np.linalg.norm(b),
                                       opposite_error=np.linalg.norm(pred-obs[test])/np.linalg.norm(obs[test])))
with open('fits.csv','x') as out:
    writer = csv.DictWriter(out,fieldnames=output[0])
    writer.writeheader()
    writer.writerows(output)
with open('best.csv','x') as out:
    writer = csv.DictWriter(out,fieldnames=['family',*output[0]])
    writer.writeheader()
    for pixel in (8,6):
        for sign in (-1,1):
            for family,thick,warped in [('flat-thin',False,False),('warped-thin',False,True),
                                        ('flat-thick',True,False),('warped-thick',True,True)]:
                fits = [r for r in output if r['pixel']==pixel and r['train_side']==sign
                        and (r['gaussian_z_sigma_arcsec']>0)==thick
                        and (r['outer_minus_inner_i']!=0)==warped]
                writer.writerow(dict(family=family,**min(fits,key=lambda r:r['train_error'])))
