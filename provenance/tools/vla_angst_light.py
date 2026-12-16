"""Measure photometric coverage and deproject the published H I beams."""
import argparse
import hashlib
from itertools import product
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy import units as u
from astropy.wcs import WCS

from vla_angst_metadata import read_csv, write_csv

ISOPHOTES = ("1_25p5", "1_26p5", "2_25p5", "2_26p5")
FIRST_TRIPLE = (40, 72, 104)


def projected_width(a, b, angle, q):
    c, s = np.cos(angle), np.sin(angle)
    singular = np.linalg.svd([[a*c,-b*s],[a*s/q,b*c/q]], compute_uv=False)
    np.testing.assert_allclose(singular.prod(), a*b/q)
    return float(singular[0])


def photometry(row, geometry, paths):
    obj = row["s4g_name"]
    image, header = fits.getdata(paths[obj+".phot.1.fits"],header=True)
    mask = fits.getdata(paths[obj+".1.final_mask.fits"])
    if image.shape != mask.shape or header["BUNIT"].upper() != "MJY/SR":
        raise ValueError(f"Unmatched image, mask or intensity unit for {obj}")
    sky = WCS(header).celestial
    tangent = sky.deepcopy()
    tangent.sip = None
    x0, y0 = (sky.wcs.crpix-1).tolist()
    center = SkyCoord(float(geometry["ra"]),float(geometry["dec"]),unit=u.deg)
    y, x = np.indices(image.shape)
    if np.any(mask < 0):
        raise ValueError(f"Unexpected negative mask value for {obj}")
    valid = np.isfinite(image) & (mask==0)
    # Use the published centre, and mask convention. Keep the original SIP
    # WCS and directly compare a second reduction with the linear WCS.
    profiles, geometries = [], []
    for kind, wcs in (("sip",sky),("linear",tangent)):
        positions = wcs.pixel_to_world(x,y).transform_to(center.skyoffset_frame())
        east, north = positions.lon.arcsec, positions.lat.arcsec
        radius = np.hypot(east,north)
        angles = (np.arctan2(north,east)+np.pi) % (2*np.pi)
        sectors = np.floor(angles*12/(2*np.pi)).astype(int)
        sky_region = (radius>=145.) & (radius<185.) & valid
        sky_levels = [float(np.median(image[sky_region & (sectors==s)]))
                      for s in range(12) if np.count_nonzero(sky_region & (sectors==s))>=30]
        if len(sky_levels)<8:
            raise ValueError(f"Insufficient sky sectors in {obj} using {kind}")
        sky_level = float(np.median(sky_levels))
        sky_mad = float(1.4826*np.median(abs(np.asarray(sky_levels)-sky_level)))
        for key, thickness in product(ISOPHOTES,(0.,.2)):
            axis = 1.-float(geometry["ellip"+key])
            q = np.sqrt((axis**2-thickness**2)/(1.-thickness**2))
            pa = np.deg2rad(float(geometry["pa"+key]))
            if not (0.<q<=1.):
                raise ValueError(f"Invalid deprojected axis ratio in {obj}")
            along = east*np.sin(pa)+north*np.cos(pa)
            across = east*np.cos(pa)-north*np.sin(pa)
            rho = np.hypot(along,across/q)
            for weighting in ("natural","robust"):
                a,b,angle = [float(row[weighting+suffix]) for suffix in
                             ("_major_arcsec","_minor_arcsec","_pa_deg")]
                beam = projected_width(a,b,np.deg2rad(angle)-pa,q)
                if kind=="sip":
                    geometries.append(dict(name=row["name"],isophote=key,thickness=thickness,
                                           axis=q,pa_deg=np.rad2deg(pa),weighting=weighting,
                                           width_arcsec=beam,major_bound_arcsec=a/q))
            for r in FIRST_TRIPLE:
                ring = (rho>=r-4.) & (rho<r+4.)
                vals = image[ring & valid] - sky_level
                profiles.append(dict(name=row["name"],wcs=kind,isophote=key,thickness=thickness,
                                     radius_arcsec=r,coverage=len(vals)/max(1,int(ring.sum())),
                                     sky_mjy_sr=sky_level,sky_mad_mjy_sr=sky_mad,
                                     sky_sectors=len(sky_levels),
                                     median_mjy_sr=float(np.median(vals)) if len(vals) else "",
                                     mean_mjy_sr=float(np.mean(vals)) if len(vals) else ""))
    # Tabulate, without fitting, the possible astrometric shift at the
    # reference position and all edges of the observed image.
    xprobe=[x0,0,0,image.shape[1]-1,image.shape[1]-1]
    yprobe=[y0,0,image.shape[0]-1,0,image.shape[0]-1]
    drift = sky.pixel_to_world(xprobe,yprobe).separation(tangent.pixel_to_world(xprobe,yprobe)).arcsec
    return profiles, geometries, dict(name=row["name"],sip_applied=int(sky.sip is not None),
                                       reference_shift_arcsec=drift[0],max_image_corner_arcsec=max(drift[1:]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("metadata",type=Path)
    parser.add_argument("images",type=Path)
    args = parser.parse_args()
    info = read_csv(args.metadata/"s4g_inputs.csv")
    paths = {row["file"]: args.images/row["file"] for row in info}
    for row in info:
        if hashlib.sha256(paths[row["file"]].read_bytes()).hexdigest()!=row["sha256"]:
            raise ValueError(f"Image hash mismatch for {row['file']}")
    cat = {row["object"]:row for row in read_csv(args.metadata/"s4g_geometry.csv")}
    selected = [row for row in read_csv(args.metadata/"screen.csv") if int(row["metadata_candidate"])]
    if len(selected)!=5 or set(cat)!={row["s4g_name"] for row in selected}:
        raise ValueError("Missing or additional candidate in the frozen sample")
    profiles, beams, shifts = [], [], []
    for row in selected:
        shape, beam, shift = photometry(row,cat[row["s4g_name"]],paths)
        profiles.extend(shape)
        beams.extend(beam)
        shifts.append(shift)
    write_csv(Path("profiles.csv"),profiles)
    write_csv(Path("beams.csv"),beams)
    write_csv(Path("astrometry.csv"),shifts)


if __name__=="__main__":
    main()
