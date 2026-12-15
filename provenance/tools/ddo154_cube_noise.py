"""Inspect AW605 headers or measure paired spatial and spectral noise diagnostics."""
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
        stem = f"DDO154_{weight}_"
        path = folder/(stem+"ICL001.FITS")
        ref = fits.getheader(folder/(stem+"X0_P_R.FITS"))
        with fits.open(path,memmap=True) as hdul:
            hdul.verify("exception")
            h = hdul[0].header
            if (hdul[0].shape!=(1,108,1024,1024) or h["BUNIT"]!="JY/BEAM"
                    or h["OBSERVER"]!="AW605" or h["OBJECT"]!="DDO154"
                    or h["VELREF"]!=2 or h["CTYPE3"]!="FELO-HEL" or h["RESTFREQ"]!=1420405750.
                    or h["BITPIX"]!=-32 or h["CRPIX3"]!=55 or h["CRVAL3"]!=375000.):
                raise ValueError("Unexpected AW605 cube")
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
            velocity = spec.pixel_to_world_values(np.arange(108))/1000
            edges = spec.pixel_to_world_values(np.arange(109)-.5)/1000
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
    return dict(files=records,shape=[108,1024,1024],units="Jy/beam",velocity_kms=grid.tolist(),edges_kms=bounds.tolist(),
                ctype=h["CTYPE3"],converted=spec.wcs.ctype[0],velref=h["VELREF"])


def summarize(pair):
    # Axis order is weighting, channel, row, column. Keep the two sides separate.
    a = np.asarray(pair,dtype=float)
    if a.ndim!=4 or a.shape[0]!=2 or min(a.shape[1:])<7 or not np.isfinite(a).all():
        raise ValueError("Missing or invalid noise samples")
    means = a.mean(axis=(2,3))
    a = a-means[:,:,None,None]
    rms = np.sqrt(np.mean(a*a,axis=(2,3)))
    if np.any(rms<=0):
        raise ValueError("Empty channel")
    def lag(axis,k):
        left = np.moveaxis(a,axis,-1)[...,:-k]
        right = np.moveaxis(a,axis,-1)[...,k:]
        l,r = left.reshape(2,-1),right.reshape(2,-1)
        return ((l@r.T)/np.outer(np.linalg.norm(l,axis=1),np.linalg.norm(r,axis=1))).tolist()
    return dict(means=means.tolist(),rms=rms.tolist(),
                cross_by_channel=(np.mean(a[0]*a[1],axis=(1,2))/(rms[0]*rms[1])).tolist(),
                correlations={name:{str(k):lag(axis,k) for k in lags}
                              for axis,name,lags in ((1,"channel",(1,2,3,4)),(2,"row",(1,2,4,6)),
                                                     (3,"column",(1,2,4,6)))})


def run(folder,metadata):
    grid = np.array(metadata["velocity_kms"])
    out = {}
    for label,sign in (("high",1),("low",-1)):
        delta = sign*(grid-375.)
        idx = np.flatnonzero((delta>=90)&(delta<=115))
        if len(idx)<7 or not np.all(np.diff(idx)==1):
            raise ValueError("Invalid sideband")
        pair = []
        for record in metadata["files"]:
            with fits.open(folder/record["file"],memmap=True) as hdul:
                pair.append(hdul[0].data[0,idx,256:768,256:768].copy())
        out[label] = dict(channel_fits=(idx+1).tolist(),**summarize(pair))
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("--headers-only",action="store_true")
    parser.add_argument("--rings",action="store_true")
    parser.add_argument("--directions",action="store_true")
    parser.add_argument("--matched",action="store_true")
    args = parser.parse_args()
    args.directions = args.directions or args.matched
    args.rings = args.rings or args.directions
    if args.rings and args.headers_only:
        parser.error("Ring extraction needs cube data")
    info = inspect(args.folder)
    if not args.headers_only:
        info["sidebands"] = run(args.folder,info)
    if args.rings:
        from ddo154_ring_noise import run as measure
        if args.matched:
            info["rings"],info["matched"] = measure(args.folder,info,matched=True)
        else:
            info["rings"] = measure(args.folder,info)
    if args.directions:
        from ddo154_noise_direction import run as directions
        info["directions"] = directions(info["rings"])
        if args.matched:
            info["matched"]["directions"] = directions(info["matched"]["common"])
    print(json.dumps(info,indent=2,allow_nan=False))
