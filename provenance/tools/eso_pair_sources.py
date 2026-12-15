"""Measure tracer coverage and construct resolved, velocity-blind sources for two ESO discs."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.wcs import WCS

from eso444_mhongoose_hi import read_image, load_maps, CONFIGS, HI_MASS_PER_FLUX
from ngc1744_disc import redistribute
from ngc1744_stellar_photometry import ellipse_radius, fits_linear_wcs
from ddo154_hi_force import HELIUM_FACTOR
from ddo52_fixed_field import write_csv

TARGETS = {
    "ESO300-014": ("03h09m39.73s", "-41d02m10.7s", 59., 170., 10.9),
    "ESO302-014": ("03h51m40.90s", "-38d27m57.0s", 34., 135., 16.8),
}
RADII = np.arange(8.,208.,16.)
RAYS = (np.array([0,32])[:,None]+np.arange(-5,6)) % 64
PUBLIC = Path(__file__).resolve().parents[1]/"results/eso_pair_public"


def axes(inc, pa):
    i,p = np.deg2rad([inc,pa])
    return np.array([[np.sin(p),np.cos(p)],[np.cos(p)/np.cos(i),-np.sin(p)/np.cos(i)]])


def positions(sky, origin, rotation):
    offsets = sky.transform_to(origin.skyoffset_frame())
    return rotation @ np.array([offsets.lon.arcsec, offsets.lat.arcsec])


def balanced(r, flux, edges):
    """Merge each negative annulus inward (first bin outward), keeping all signed mass."""
    if not (np.isfinite(flux).all() and flux.sum() > 0 and r.min() >= 0 and r.max() < edges[-1]):
        raise ValueError("Invalid signed source or incomplete annuli")
    while True:
        bins = np.searchsorted(edges,r,side="right")-1
        bad = np.flatnonzero(np.bincount(bins, weights=flux)<0)
        if not bad.size:
            break
        edges = np.delete(edges,max(1,bad[0]))
    values, sums, _ = redistribute(r,flux,edges)
    np.testing.assert_allclose(values.sum(),flux.sum(),rtol=1e-11)
    return values, dict(edges_arcsec=edges.tolist(), signed=sums.tolist(),
                        removed_negative_fraction=float(-flux[flux<0].sum()/flux.sum()))


def stars(folder, row, distance, *, restore_edges=False):
    label = row["object"]
    image, hdr = read_image(folder/f"{label}.phot.1.fits")
    mask, mh = read_image(folder/f"{label}.1.final_mask.fits")
    keys = "CTYPE1 CTYPE2 CRVAL1 CRVAL2 CRPIX1 CRPIX2 CD1_1 CD1_2 CD2_1 CD2_2".split()
    if (image.shape != mask.shape or any(hdr[k]!=mh[k] for k in keys)
            or hdr["BUNIT"].strip() != "MJy/sr"):
        raise ValueError("Unregistered IRAC mosaic or unexpected units")
    wcs = fits_linear_wcs(hdr)
    data = np.genfromtxt(folder/f"{label}.1fx2a_noclean_fin.dat",
                         usecols=(5,7,9,11,46,47,50),missing_values="INDEF",filling_values=np.nan)
    data = data[(data[:,-1]>0) & np.isfinite(data).all(axis=1)]
    np.testing.assert_allclose(data[:,:4],np.broadcast_to(data[0,:4],data[:,:4].shape))
    ellipticity, pa, x, y = data[0,:4]
    centre = (x-1,y-1)
    origin = wcs.pixel_to_world(*centre)
    cat = SkyCoord(float(row["ra"]),float(row["dec"]),unit="deg")
    separation = origin.separation(cat).arcsec
    outer = float(row["sma1_25p5"])
    if (separation > .2 or not np.all(np.diff(data[:,-1])>0)
            or not data[0,-1]<outer<data[-1,-1]):
        raise ValueError(f"Check P3 centre or aperture {separation} {outer}")
    area = abs(np.linalg.det(wcs.pixel_scale_matrix))
    pad = int(np.ceil(outer/(3600*np.sqrt(area))))+2 if restore_edges else 0
    shape = tuple(n+2*pad for n in image.shape)
    radii = ellipse_radius(shape,(centre[0]+pad,centre[1]+pad),1-ellipticity,np.deg2rad(pa),3600*np.sqrt(area))
    if min(a.min() for a in [radii[0],radii[-1],radii[:,0],radii[:,-1]]) <= outer:
        raise ValueError("Incomplete stellar ellipse")
    yy, xx = np.nonzero(radii<outer)
    r = radii[yy,xx]
    edges = np.r_[np.arange(0,outer,2.),outer]
    bins = np.searchsorted(edges,r,side="right")-1
    yy,xx = yy-pad,xx-pad
    inside = (yy>=0)&(xx>=0)&(yy<image.shape[0])&(xx<image.shape[1])
    samples = np.full(len(xx),np.nan)
    samples[inside] = image[yy[inside],xx[inside]]
    valid = np.zeros_like(inside)
    valid[inside] = mask[yy[inside],xx[inside]]==0
    valid &= np.isfinite(samples)&(samples!=0)
    samples -= float(row["sky1"])
    count = np.bincount(bins[valid],minlength=len(edges)-1)
    if np.any((count==0)&(np.bincount(bins,minlength=len(count))>0)):
        raise ValueError("Fully masked stellar annulus")
    mean = np.bincount(bins[valid],weights=samples[valid],minlength=len(count))/np.maximum(count,1)
    flux = np.where(valid,samples,mean[bins])*area*1e9*np.deg2rad(1.)**2
    positive, audit = balanced(r,flux,edges)
    if restore_edges:
        audit.update(outside_fraction=float(1-inside.mean()),
                     outside_flux_fraction=float(positive[~inside].sum()/positive.sum()),
                     min_unmasked_coverage=float(np.min(count/np.bincount(bins,minlength=len(count)))))
    raw, corrected = (float(np.interp(outer,data[:,-1],3631e3*10**(-.4*data[:,k]))) for k in (4,5))
    lsun = (distance*1e5)**2/(1000*280.9*10**(-.4*3.24))
    mass = positive*(corrected/flux.sum())*lsun*.5
    total = float(3631e3*10**(-.4*float(row["mag1"])))
    audit.update(p3_raw_mjy=raw,p3_corrected_mjy=corrected,restored_mjy=float(flux.sum()),
                 cat_total_mjy=total, masked_fraction=float(1-valid.mean()),aperture_arcsec=outer,
                 catalogue_offset_arcsec=float(separation),star_mass_msun=float(mass.sum()),
                 sky_MJy_sr=float(row["sky1"]),sky_error_MJy_sr=float(row["esky1"]),
                 p3_ra_deg=float(origin.icrs.ra.deg),p3_dec_deg=float(origin.icrs.dec.deg))
    return origin, wcs.pixel_to_world(xx,yy), mass, audit


def hi_map(folder, cfg, origins, distance):
    mask,hdr = read_image(folder/f"{cfg}_mask-2d.fits")
    wcs = WCS(hdr).celestial
    y,x = np.nonzero(mask>0)
    labels = []
    for origin in origins.values():
        cx,cy = wcs.world_to_pixel(origin)
        k = np.argmin((x-cx)**2+(y-cy)**2)
        labels.append(int(mask[y[k],x[k]]))
    if len(set(labels))!=1:
        raise ValueError(f"Centres select different sources {labels}")
    sky,flux,meta = load_maps(folder,cfg,distance_mpc=distance,source_label=labels[0])
    positive,_ = read_image(folder/f"{cfg}_mom0_pb.fits")
    support = (mask==labels[0])&np.isfinite(positive)&(positive>0)
    return sky,flux,meta,wcs,support


def tracer(wcs,support,origin,rotation):
    angle = RAYS*2*np.pi/64
    xy = RADII[:,None,None,None]*np.stack((np.cos(angle),np.sin(angle)),axis=-1)
    east,north = np.moveaxis(xy@np.linalg.inv(rotation).T,-1,0)
    sky = SkyCoord(east*u.arcsec,north*u.arcsec,frame=origin.skyoffset_frame()).icrs
    np.testing.assert_allclose(positions(sky.ravel(),origin,rotation).T,xy.reshape(-1,2),atol=1e-6)
    y,x = wcs.world_to_array_index(sky)
    inside = (x>=0)&(y>=0)&(x<support.shape[1])&(y<support.shape[0])
    ok = np.zeros_like(inside)
    ok[inside] = support[y[inside],x[inside]]
    return ok.all(axis=1)

def prepare(folder,output,*,targets=TARGETS,photometry=PUBLIC/"s4gcat.csv"):
    output.mkdir()
    summary,rows = {}, []
    with photometry.open() as file:
        catalog = {r["object"]:r for r in csv.DictReader(file)}
    for label,(ra,dec,inc,pa,d) in targets.items():
        root = folder/label.lower().replace("-","-g")
        rotation = axes(inc,pa)
        scale = d*1000*np.deg2rad(1/3600)
        p3,light,sm,phot = stars(root,catalog[label],d)
        kin = SkyCoord(ra,dec,frame="icrs")
        origins = {"kin":kin,"p3":p3}
        separation = float(p3.separation(kin).arcsec)
        info = dict(distance_mpc=d,inc_deg=inc,pa_deg=pa,kpc_arcsec=scale,
                    offset_arcsec=separation,photometry=phot,radio={},sources={})
        summary[label] = info
        for cfg in CONFIGS:
            sky,flux,radio,wcs,mask = hi_map(root,cfg,origins,d)
            info["radio"][cfg] = radio
            for name,origin in origins.items():
                key = cfg+"_"+name
                xy = positions(sky,origin,rotation)
                r = np.hypot(*xy)
                edges = np.arange(0,16*(int(r.max()/16)+2),16.)
                gm,hi = balanced(r,flux,edges)
                gm *= HI_MASS_PER_FLUX*d**2*HELIUM_FACTOR
                np.testing.assert_allclose(gm.sum(),radio["total_detected_hi_mass_msun"]*HELIUM_FACTOR)
                stars_xy = positions(light,origin,rotation)
                gas_xy = xy*scale
                paired = tracer(wcs,mask,origin,rotation)
                hi.update(gas_msun=float(gm.sum()),max_abs_kpc=float(abs(gas_xy).max()),
                          pair_counts=paired.sum(axis=1).tolist())
                info["sources"][key] = hi
                np.savez_compressed(output/f"{label}_{key}.npz", stars_xy=stars_xy*scale,
                                    stars_msun=sm,gas_xy=gas_xy,gas_msun=gm,paired=paired)
                rows.append(dict(galaxy=label,origin=name,map=cfg,separation_arcsec=separation,
                                 stars_msun=sm.sum(),gas_msun=gm.sum(),max_abs_kpc=hi["max_abs_kpc"],
                                 full_triplets=sum(int(paired[k:k+5:2].all()) for k in range(9)),
                                 **{f"pairs_{int(a)}":int(b) for a,b in zip(RADII,paired.sum(1))}))
                print(label,key,hi["pair_counts"],hi["max_abs_kpc"],flush=True)
    write_csv(output/"coverage.csv",rows)
    (output/"sources.json").write_text(json.dumps(summary,allow_nan=False,indent=2)+"\n")


if __name__ == "__main__":
    prepare(*map(Path,sys.argv[1:]))
