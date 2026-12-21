"""Measure W1 point-source widths and ring coverage in a native unWISE cutout."""
import gzip
import io
import sys
import tarfile
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from vla_angst_metadata import read_csv, write_csv


def load_w1(root):
    prefix = "unwise-1250m258-w1-"
    with tarfile.open(root/"w1.tar.gz") as archive:
        a = archive.extractfile(prefix+"img-m.fits").read()
        b = gzip.decompress(archive.extractfile(prefix+"invvar-m.fits.gz").read())
    with fits.open(io.BytesIO(a)) as image, fits.open(io.BytesIO(b)) as weights:
        wcs = WCS(image[0].header).celestial
        image_data = image[0].data.astype(float)
        ivar = weights[0].data.astype(float)
        assert ivar.shape == image_data.shape == (320,320)
        pixels = np.array([[0,0],[160,160],[319,319]])
        ref = WCS(weights[0].header).celestial
        assert np.max(wcs.pixel_to_world(*pixels.T).separation(ref.pixel_to_world(*pixels.T)).arcsec)<.01
    return image_data, ivar, wcs


def fit_core(image, ivar, x, y, family):
    # Widths are effective widths of the sampled mosaic, including the pixel response.
    iy, ix = np.mgrid[round(y)-4:round(y)+5, round(x)-4:round(x)+5]
    dx, dy = ix-x, iy-y
    z = image[iy,ix]
    bg = np.median(z[np.hypot(dx,dy)>3.5])
    amp = np.max(z)-bg
    if amp <= 0 or np.any(~np.isfinite(z)) or np.any(ivar[iy,ix]<=0):
        return None
    z = (z-bg)/amp
    disk = np.hypot(dx,dy) <= (2.8 if family=="Gaussian" else 4.)
    def residual(p):
        cx,cy,sx,sy,angle,peak,sky,beta=p
        cs,sn=np.cos(angle),np.sin(angle)
        a=(cs*(dx-cx)+sn*(dy-cy))/sx
        b=(-sn*(dx-cx)+cs*(dy-cy))/sy
        q=a*a+b*b
        shape = np.exp(-.5*q) if family=="Gaussian" else (1 + (2**(1/beta)-1)*q)**(-beta)
        return (sky+peak*shape-z)[disk]
    fit=least_squares(residual, [0,0,1.2,1.15,0,1.,0,3.],
                      bounds=([-1.5,-1.5,.4,.4,-np.pi,.4,-.2,1.1],
                              [1.5,1.5,3.5,3.5,np.pi,2.,.3,15.]),max_nfev=300)
    if not fit.success:
        return None
    cx,cy,sx,sy,angle,peak,_,_=fit.x
    rms=np.sqrt(np.mean(fit.fun**2))/peak
    if rms > .08 or np.hypot(cx,cy)>1.25 or min(sx,sy)<.41 or max(sx,sy)>3.49:
        return None
    scale = 2*np.sqrt(2*np.log(2)) if family=="Gaussian" else 2.
    rot=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
    return rot@np.diag([scale*sx,scale*sy]), rms


def measure(root, results, output):
    host, = [r for r in read_csv(results/"phangs_v4_annuli/sources.csv") if r["galaxy"]=="NGC2566"]
    quartet, = read_csv(results/"phangs_rings_1800866/matches.csv")
    center=SkyCoord(float(host["RA_DEG"]),float(host["DEC_DEG"]),unit="deg")
    d=float(host["DIST_MPC"])
    inc=np.deg2rad(float(host["INCL_DEG"]))
    pa=np.deg2rad(float(host["PA_DEG"]))
    radii=np.array([float(quartet[k]) for k in "abcd"])
    ang=np.rad2deg(radii/(1000*d))*3600
    gap=np.min(np.diff(np.sort(ang)))
    image,ivar,w=load_w1(root)
    ref=read_csv(root/"psc.csv")
    coords=SkyCoord([float(t["ra"]) for t in ref],[float(t["dec"]) for t in ref],unit="deg")
    xy=np.array(w.world_to_pixel(coords)).T
    dist,_=cKDTree(xy).query(xy,k=2)
    sources=[]
    psf=[]
    plane=np.array([[np.sin(pa),np.cos(pa)],[np.cos(pa),-np.sin(pa)]])
    project=np.diag([1.,1./np.cos(inc)])@plane
    for j,t in enumerate(ref):
        x,y=xy[j]
        if (min(x,y)<6 or max(x,y)>313 or center.separation(coords[j]).arcsec<170
                or not 9<=float(t["k_m"])<=12.5 or t["ph_qual"][-1]!="A"
                or t["cc_flg"][-1]!="0" or dist[j,1]<7):
            continue
        sources.append(j)
        for family in ("Gaussian","Moffat"):
            fit=fit_core(image,ivar,x,y,family)
            if fit is None:
                continue
            shape,rms=fit
            sky=3600*w.pixel_scale_matrix@shape
            axis=np.linalg.svd(sky,compute_uv=False)
            deproj=np.linalg.svd(project@sky,compute_uv=False)[0]
            psf.append(dict(source=j,profile=family,major_arcsec=axis[0],minor_arcsec=axis[1],
                            gap_beams=gap/deproj,rms_over_peak=rms))
    assert len(set(r["source"] for r in psf)) >= 5
    write_csv(output/"psf.csv",psf)
    meta=[dict(n_catalog=len(ref),n_selected=len(sources),n_fits=len(psf))]
    write_csv(output/"selection.csv",meta)
    # Quantify ring coverage before and after a fixed foreground-source mask.
    phase=np.arange(720)*2*np.pi/720
    stars=coords[np.array([float(t["k_m"])<=13.5 for t in ref])]
    rings=[]
    for r,s in zip(radii,ang):
        a,b = s*np.cos(phase), s*np.cos(inc)*np.sin(phase)
        pts=center.directional_offset_by(pa*u.rad+np.arctan2(b,a)*u.rad,np.hypot(a,b)*u.arcsec)
        ix,iy=np.rint(w.world_to_pixel(pts)).astype(int)
        inside=(ix>=0)&(iy>=0)&(ix<320)&(iy<320)
        use=inside.copy()
        use[inside] &= (ivar[iy[inside],ix[inside]]>0)&np.isfinite(image[iy[inside],ix[inside]])
        _,sep,_=pts.match_to_catalog_sky(stars)
        for mask in (0.,9.,15.):
            clear=use & (sep.arcsec>=mask)
            rings.append(dict(r_kpc=r,mask_arcsec=mask,in_image=inside.mean(),
                              valid=use.mean(),unmasked=clear.mean()))
    write_csv(output/"coverage.csv",rings)


if __name__ == "__main__":
    measure(*(Path(v) for v in sys.argv[1:]))
