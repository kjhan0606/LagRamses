"""Inspect AH843 headers or measure paired spatial and spectral noise diagnostics."""
import argparse
import json
from pathlib import Path
import re

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np


def inspect(folder):
    records = []
    for weight in ("NA","R"):
        stem = f"DDO133_{weight}_"
        path = folder/"noise_cubes"/(stem+"ICL001.FITS")
        ref = fits.getheader(folder/(stem+"X0_P_R.FITS"))
        with fits.open(path,memmap=True) as hdul:
            hdul.verify("exception")
            h = hdul[0].header
            if (hdul[0].shape!=(1,102,1024,1024) or h["BUNIT"]!="JY/BEAM"
                    or h["OBSERVER"]!="AH843" or h["OBJECT"]!="DDO133"
                    or h["VELREF"]!=2 or h["CTYPE3"]!="FELO-HEL" or h["RESTFREQ"]!=1420405752.
                    or h["BITPIX"]!=-32 or h["CRPIX3"]!=52 or h["CRVAL3"]!=331000.):
                raise ValueError("Unexpected AH843 cube")
            tail = hdul.fileinfo(len(hdul)-1)
            if tail["datLoc"]+tail["datSpan"]!=path.stat().st_size:
                raise ValueError("Incomplete FITS file")
            sky = WCS(h)
            if sky.celestial.to_header()!=WCS(ref).celestial.to_header():
                raise ValueError("Sky coordinates differ")
            def beam(header):
                m = re.search(r"AIPS +CLEAN BMAJ=\s*(\S+) BMIN=\s*(\S+) BPA=\s*(\S+)","\n".join(header["HISTORY"]))
                return list(map(float,m.groups()))
            if beam(h)!=beam(ref):
                raise ValueError("Restoring beams differ")
            spec = sky.spectral
            if spec.wcs.ctype[0]!="VOPT-F2W" or spec.wcs.cunit[0]!="m/s":
                raise ValueError("Unexpected velocity convention")
            velocity = spec.pixel_to_world_values(np.arange(102))/1000
            edges = spec.pixel_to_world_values(np.arange(103)-.5)/1000
            if not np.all((edges[:-1]>velocity)&(velocity>edges[1:])):
                raise ValueError("Invalid channel boundaries")
            if not np.all(np.diff(velocity)<0):
                raise ValueError("Invalid spectral ordering")
            if records:
                np.testing.assert_array_equal(velocity,grid)
                np.testing.assert_array_equal(edges,bounds)
                if sky.celestial.to_header()!=base:
                    raise ValueError("Unmatched weightings")
            else:
                grid,base,bounds = velocity,sky.celestial.to_header(),edges
            records.append(dict(file=path.name,bytes=path.stat().st_size,beam_deg=beam(h),
                                extensions=len(hdul)-1))
    return dict(files=records,shape=[102,1024,1024],units="Jy/beam",velocity_kms=grid.tolist(),edges_kms=bounds.tolist(),
                ctype=h["CTYPE3"],converted=spec.wcs.ctype[0],velref=h["VELREF"])


from ddo154_cube_noise import summarize
from scipy.ndimage import map_coordinates
import sys

def centroid(a, dv, beamratio):
    # Linearized least squares around a known Gaussian centroid.
    v=(np.arange(len(a))-len(a)//2)*dv
    profile=np.exp(-.5*(v/8)**2)*.100*beamratio/(8*np.sqrt(2*np.pi))
    deriv=profile*v/64
    weights=deriv/(deriv@deriv)
    np.testing.assert_allclose(weights@np.stack([np.ones_like(v),profile,deriv],1),[0,0,1],atol=1.e-10)
    return np.tensordot(weights,a,axes=1)

def harmonic(image,pa,flux=None):
    t=np.arange(256)*np.pi/128
    p=np.deg2rad(pa)
    x,y=np.cos(t),np.sin(t)*np.cos(np.deg2rad(38.9))
    ring=np.arange(110,166,11)[:,None]/1.5
    offsets=np.stack([ring*(x*np.cos(p)-y*np.sin(p)),-ring*(x*np.sin(p)+y*np.cos(p))])
    centers=np.stack(np.meshgrid(np.arange(128,385,8),np.arange(128,385,8))).reshape(2,-1)
    coords=offsets[:,None]+centers[:,:,None,None]
    if coords.min()<0 or coords.max()>=511:
        raise ValueError("Aperture outside image")
    samples=map_coordinates(image,coords,order=1)
    if flux is not None:
        brightness,center=flux
        f=map_coordinates(brightness,offsets+np.array(center)[:,None,None],order=1)
        design=np.stack([np.ones_like(t)]+[fun(m*t) for m in (1,3,5) for fun in (np.cos,np.sin)],axis=1)
        X=f[:,:,None]*design[None,:,:]
        if np.max(np.linalg.cond(X))>100:
            raise ValueError("Poor azimuth coverage")
        op=np.linalg.pinv(X)
        np.testing.assert_allclose(op@X,np.tile(np.eye(7),(6,1,1)),atol=1e-11)
        h=np.einsum("rij,nrj->nir",op[:,1:],samples)
        return h.reshape(len(samples),36),f
    basis=np.stack([f(m*t) for m in (1,3) for f in (np.cos,np.sin)])
    return (basis@samples.transpose(0,2,1)/128).reshape(len(centers.T),24)

def tracer(mode,folder):
    path=folder/f"DDO133_{mode}_X0_P_R.FITS"
    with fits.open(path) as hdul:
        h=hdul[0].header
        if h["BUNIT"]!="JY/B*M/S":
            raise ValueError("Flux units")
        im=hdul[0].data.squeeze().astype(float)
        im=np.where(np.isfinite(im)&(im>0),im/1000,0.)
        sky=WCS(h).celestial
        np.testing.assert_allclose(sky.wcs.cdelt*3600,[-1.5,1.5],atol=1e-5)
        return im,sky.world_to_pixel_values(*json.loads(Path("geometry.json").read_text())["p3_icrs_deg"])[::-1]

if __name__=="__main__":
    folder=Path(sys.argv[1])
    meta=inspect(folder)
    grid=np.array(meta["velocity_kms"])
    areas=[np.prod(r["beam_deg"][:2]) for r in meta["files"]]
    meta["sides"]={}
    results={}
    maps=[tracer(mode,folder) for mode in ("NA","R")]
    for label,sign in (("high",1),("low",-1)):
        idx=51-sign*np.arange(29,44)
        idx.sort()
        if np.min(sign*(grid[idx]-331))<74:
            raise ValueError("Central channels excluded")
        pair=[]
        for rec in meta["files"]:
            with fits.open(folder/"noise_cubes"/rec["file"],memmap=True) as hdul:
                pair.append(hdul[0].data[0,idx,256:768,256:768].astype(float))
        info=summarize(pair)
        meta["sides"][label]=dict(channels=(idx+1).tolist(),**info)
        print(label,"channels",idx+1,"median mJy",np.median(info["rms"],axis=1)*1000,
              "median cross",np.median(info["cross_by_channel"]),"lag1",np.diag(info["correlations"]["channel"]["1"]))
        images=[centroid(a,np.median(np.diff(grid[idx])),area/areas[1]) for a,area in zip(pair,areas)]
        for pa in (0,20):
            h=np.column_stack([harmonic(im,pa) for im in images])
            cov=np.cov(h.T)
            sd=np.sqrt(cov.diagonal())
            results[f"{label}_{pa}"]=cov
            print(label,pa,"median sigma3 NA,R",np.median(sd.reshape(2,24)[:,12:],axis=1),
                  "median cross3",np.median(np.diag(cov[:24,24:])[12:]/sd[12:24]/sd[36:]))
        trials=[]
        for im,area,tr in zip(images,areas,maps):
            h,f=harmonic(im*.100*area/areas[1],20,tr)
            trials.append(h)
            print(label,"mean Jy km/s",np.mean(f,axis=1),"fraction positive",np.mean(f>0,axis=1))
            print("sigma3 cos,sin",np.std(h,axis=0,ddof=1)[12:24])
        cov=np.cov(np.column_stack(trials).T)
        results[label+"_flux"]=cov
        sd=np.sqrt(cov.diagonal())
        print(label,"flux median sigma3 NA,R",np.median(sd.reshape(2,36)[:,12:24],axis=1),
              "median cross3",np.median(np.diag(cov[:36,36:])[12:24]/sd[12:24]/sd[48:60]))
    np.savez_compressed("cov.npz",**results)
    Path("noise.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
