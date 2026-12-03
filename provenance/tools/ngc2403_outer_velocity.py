"""Measure the azimuthal support of the NGC 2403 outer H I rotation feature."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from ngc2403_cpu512_radial_holdout import sha256
from ngc2403_radial_contrast import contrast_weights


HASHES = {
    "NA_MOM0": "93082ffbe2cade7d47a58567b16c761d1f8f3af38a142044964b60af1622e313",
    "NA_MOM1": "d0a8d698d1e2685e8cc3d6f03642dacbc30202bc4c2daa20dd14a25a0ccbca1a",
    "RO_MOM0": "025548b047cf029e4fa1813e1a0affdcefda6e080f1dcca04d2e386d9374b2ed",
    "RO_MOM1": "29e3808e47286b230607a88a51d5174e62baa1b83a981a04aa45c1d4ee6f85a6",
}
VSYS = 132.8
RA = 15*(7+36/60+51.1/3600)
DEC = 65+36/60+2.9/3600
RADII = np.array([13., 15., 17.])


def load_maps(directory):
    maps = {}
    ref = None
    for key, expected in HASHES.items():
        path = directory/f"NGC_2403_{key}_THINGS.FITS"
        if sha256(path) != expected:
            raise ValueError(f"THINGS checksum mismatch at {path}")
        with fits.open(path, memmap=True) as hdu:
            header = hdu[0].header
            wcs = WCS(header).celestial
            plane = hdu[0].data.squeeze().copy()
        unit = "METR/SEC" if key.endswith("1") else "JY/B*M/S"
        if plane.shape != (2048, 2048) or header["OBJECT"] != "NGC2403" or header["BUNIT"].strip() != unit:
            raise ValueError(f"Unexpected THINGS map or units at {path}")
        if ref is not None and wcs.to_header_string() != ref.to_header_string():
            raise ValueError("The two reductions must use the same celestial grid")
        ref = wcs
        maps[key] = plane/1000 if key.endswith("1") else plane
    return maps, ref


def offsets(wcs, shape):
    """Tangent-plane coordinates east and north of the Table 2 centre."""
    east, north = np.empty(shape), np.empty(shape)
    dec0 = np.deg2rad(DEC)
    xx = np.arange(shape[1])
    for start in range(0, shape[0], 128):
        stop = min(start+128,shape[0])
        x,y = np.meshgrid(xx,np.arange(start,stop))
        ra, dec = wcs.pixel_to_world_values(x,y)
        dra, dec = np.deg2rad(ra-RA), np.deg2rad(dec)
        den = np.sin(dec)*np.sin(dec0) + np.cos(dec)*np.cos(dec0)*np.cos(dra)
        east[start:stop] = (3200*np.cos(dec)*np.sin(dra))/den
        north[start:stop] = 3200*(np.sin(dec)*np.cos(dec0)-np.cos(dec)*np.sin(dec0)*np.cos(dra))/den
    return east, north


def ring_pixels(east, north, inc, pa, radius):
    inc, pa = np.deg2rad([inc, pa])
    major = east*np.sin(pa)+north*np.cos(pa)
    minor = (east*np.cos(pa)-north*np.sin(pa))/np.cos(inc)
    r = np.hypot(major,minor)
    idx = np.nonzero((r >= radius-.25) & (r < radius+.25))
    theta = np.arctan2(minor[idx],major[idx])
    # Sectors 0..5 cover the receding half, starting at -90 degrees.
    sector = np.floor(np.mod(theta+np.pi/2,2*np.pi)/(np.pi/6)).astype(int).clip(0,11)
    return idx, theta, sector


def ring_fit(theta, vlos, weights, inc):
    if not len(theta):
        return None
    x = np.sin(np.deg2rad(inc))*np.cos(theta)
    z = np.sin(np.deg2rad(inc))*np.sin(theta)
    target = vlos-VSYS
    leverage = float(weights @ x**2)
    if leverage <= 1e-10*weights.sum():
        return None
    speed = float((weights*x) @ target / leverage)
    # This coefficient also applies to the two individual sides.
    derivative = float(-(weights @ x)/leverage)
    design = np.column_stack((x,z))*np.sqrt(weights[:,None])
    singular = np.linalg.svd(design, compute_uv=False)
    condition = float(singular[0]/singular[1]) if len(singular)==2 and singular[1]>0 else np.inf
    joint = None
    if np.isfinite(condition) and condition < 100:
        joint = np.linalg.lstsq(design, target*np.sqrt(weights), rcond=None)[0].tolist()
    return dict(circular_speed_km_s=speed, pixels=len(theta), leverage=leverage,
                dvc_dvsys=derivative, joint_cos_sin_km_s=joint,
                joint_condition=condition if np.isfinite(condition) else None,
                residual_rms_km_s=float(np.sqrt(weights @ (target-speed*x)**2 / weights.sum())))


def measurements(theta, sector, vlos, intensity, valid, bright, inc):
    theta, sector, vlos, intensity = (a[valid] for a in (theta,sector,vlos,intensity))
    cos = np.cos(theta)
    weights = abs(cos)
    bright_mask = np.isin(sector,bright)
    selections = {"all": np.ones(len(theta),bool), "approaching": cos<0, "receding": cos>=0,
                  "omit_bright_sectors": ~bright_mask, "exclude_30deg_near_minor": abs(cos)>=.5}
    estimates = {key:ring_fit(theta[s],vlos[s],weights[s],inc) for key,s in selections.items()}
    estimates["equal_pixel_weights"] = ring_fit(theta,vlos,np.ones_like(theta),inc)
    for k in range(12):
        sel = sector!=k
        estimates[f"omit_sector_{k:02}"] = ring_fit(theta[sel],vlos[sel],weights[sel],inc)
    # Counts reflect detection. Leverage measures sensitivity to a circular speed.
    counts = np.bincount(sector,minlength=12)
    emission = np.bincount(sector,weights=intensity,minlength=12)
    projected_cosine = np.sin(np.deg2rad(inc)) * cos
    leverage = np.bincount(sector, weights=weights * projected_cosine**2, minlength=12)
    sums = {"pixels": counts, "moment0": emission, "rotation_leverage": leverage}
    support = {}
    for key,values in sums.items():
        total = values.sum()
        support[key] = dict(per_sector=values.tolist(),
                            bright_fraction=float(values[bright].sum()/total) if total>0 else None)
    return estimates, support


def analyze(directory, geometry):
    maps, wcs = load_maps(directory)
    east,north = offsets(wcs,maps["NA_MOM0"].shape)
    np.testing.assert_array_equal(geometry["radius_kpc"],RADII)
    cases, rows = {}, []
    for label in ("constant", "figure70"):
        rings = []
        by_fit = {}
        for j, radius in enumerate(RADII):
            inc,pa = 62.9,123.7
            if label == "figure70":
                inc = geometry["inclination"][j]["central_deg"]
                pa = geometry["position_angle"][j]["central_deg"]
            idx, theta, sector = ring_pixels(east,north,inc,pa,radius)
            moment = {w:maps[w+"_MOM0"][idx] for w in ("NA","RO")}
            velocity = {w:maps[w+"_MOM1"][idx] for w in ("NA","RO")}
            emission = np.isfinite(moment["NA"]) & (moment["NA"]>0)
            flux = np.bincount(sector[emission],weights=moment["NA"][emission],minlength=12)
            if min(max(flux[:6]),max(flux[6:])) <= 0:
                raise ValueError("Cannot locate emitting sectors on both sides")
            bright = np.array([np.argmax(flux[:6]),6+np.argmax(flux[6:])])
            valid = {w:np.isfinite(velocity[w]) & np.isfinite(moment[w]) & (moment[w]>0) for w in moment}
            shared = valid["NA"] & valid["RO"]
            ring = dict(radius_kpc=radius, inclination_deg=inc, pa_deg=pa, image_annulus_pixels=len(theta),
                        brightest_natural_sector_indices=bright.tolist(),
                        geometric_sector_counts=np.bincount(sector,minlength=12).tolist(), reductions={})
            for w in moment:
                for mask_kind, mask in (("native",valid[w]), ("common",shared)):
                    fits_out,support = measurements(theta,sector,velocity[w],moment[w],mask,bright,inc)
                    key = w+"_"+mask_kind
                    ring["reductions"][key] = dict(fits=fits_out, azimuth_support=support,
                                                   detected_fraction_inside_image=float(mask.mean()))
                    for selection, fit in fits_out.items():
                        by_fit.setdefault((key,selection),[]).append(fit)
            rings.append(ring)
        _, (cw,) = contrast_weights(np.log10(RADII),1)
        for (red,select), fits_out in by_fit.items():
            for model in ("circular","cos_sin"):
                speeds = []
                for fit in fits_out:
                    if fit is None or (model=="cos_sin" and fit["joint_cos_sin_km_s"] is None):
                        break
                    speeds.append(fit["circular_speed_km_s"] if model=="circular" else fit["joint_cos_sin_km_s"][0])
                if len(speeds)==3 and min(speeds)>0:
                    contrast = float(cw @ (2*np.log10(speeds)-np.log10(RADII)))
                else:
                    contrast = None
                rows.append(dict(geometry=label,reduction=red,selection=select,model=model,
                                 contrast_dex=contrast, **dict(zip(("v13","v15","v17"),speeds))))
        cases[label] = rings
    return cases, rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("data", "geometry", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    cases, rows = analyze(args.data,json.loads(args.geometry.read_text()))
    with (args.output/"ring_fits.json").open("x") as stream:
        json.dump(dict(inputs_sha256=HASHES, geometry_sha256=sha256(args.geometry), systemic_velocity_km_s=VSYS,
                       full_width_kpc=.5, sectors_deg_from_receding_major_axis=list(range(-90,271,30)),
                       cases=cases),stream,indent=2,allow_nan=False)
        stream.write("\n")
    with (args.output/"contrasts.csv").open("x",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=["geometry","reduction","selection","model","contrast_dex","v13","v15","v17"])
        writer.writeheader()
        writer.writerows(rows)
    main = [r for r in rows if r["selection"]=="all" and r["model"]=="circular"]
    if len(main)!=8 or any(r["contrast_dex"] is None or not np.isfinite(r["contrast_dex"]) for r in main):
        raise ValueError("Incomplete full-ring rotation measurement; inspect the stored sector fits")
