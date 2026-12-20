"""IC 1954 image orientations at fixed projected radii, without kinematic data."""
from pathlib import Path
import json
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from scipy.ndimage import map_coordinates

from eso444_mhongoose_hi import read_image
from eso_pair_sources import stars
from mhongoose_dr3_photometry import source_at_centres
from mhongoose_dr3_screen import open_registered_images
from ngc1744_stellar_photometry import fits_linear_wcs
from rar_wallaby_mom0_geometry import geometry, read

check = np.testing.assert_allclose
THETA = np.arange(360)*np.pi/180
RINGS = np.arange(40., 137., 16.)
RADII = RINGS[:, None, None]+np.arange(-7.5, 8.)[None, :, None]


def axis(a, b):
    return float(np.degrees(np.arctan2(b, a))/2 % 180)


def offset(a, b):
    return float((a-b+90)%180-90)


def sky_grid(centre):
    sky = SkyCoord(RADII*np.sin(THETA)*u.arcsec, RADII*np.cos(THETA)*u.arcsec,
                   frame=centre.skyoffset_frame())
    return sky


def brightness(img, valid, wcs, sky):
    x, y = wcs.world_to_pixel(sky)
    xy = [y, x]
    mask = map_coordinates(valid.astype(float), xy, order=1) > 1-1.e-10
    surface = map_coordinates(np.where(valid, img, 0.), xy, order=1)
    return np.where(mask, surface, np.nan)


def orientation(v):
    # Fit the second harmonic of the antipodal mean, positive along the brighter axis.
    assert v.shape == (16, 360)
    pairs = (v[:, :180]+v[:, 180:])/2
    phi = THETA[:180]
    basis = np.stack([np.ones_like(phi), np.cos(2*phi), np.sin(2*phi),
                      np.cos(4*phi), np.sin(4*phi)], axis=1)
    rows = []
    mask = np.isfinite(pairs)
    out = dict(min_paired_coverage=float(mask.mean(axis=1).min()))
    if out["min_paired_coverage"] < .7:
        return out
    for sample, good in zip(pairs, mask):
        a = basis[good]
        assert np.linalg.cond(a) < 50
        rows.append(np.linalg.lstsq(a, sample[good], rcond=None)[0])
    m, c, s, c4, s4 = np.mean(rows, axis=0)
    out.update(mean=m, c2=c, s2=s)
    if m > 0 and np.hypot(c, s) > 1.e-12*m:
        out.update(pa=axis(c,s), fractional_amplitude=np.hypot(c,s)/m,
                   fourth_to_second=np.hypot(c4,s4)/np.hypot(c,s))
    return out


def moments(image, wcs, centre, pa, q):
    y, x = np.nonzero(image > 0)
    sky = wcs.pixel_to_world(x, y).transform_to(centre.skyoffset_frame())
    coords = np.stack([sky.lat.arcsec, sky.lon.arcsec], axis=1)  # north, east
    weight = image[y, x].astype(float)
    r = np.linalg.norm(coords, axis=1)
    coords -= np.average(coords, axis=0, weights=weight)
    z = coords[:, 0]+1j*coords[:, 1]
    trace = weight*abs(z)**2
    quad = weight*z**2
    total = quad.sum()
    measured = axis(total.real, total.imag)
    check(offset(measured, pa), 0., atol=1.e-9)
    check(np.sqrt((trace.sum()-abs(total))/(trace.sum()+abs(total))), q, atol=1.e-10)
    result = []
    for lo, hi in ((0,40),(40,104),(104,144),(144,np.inf),(0,104),(104,np.inf),(0,np.inf)):
        select = (r >= lo)&(r < hi)
        vec = quad[select].sum()
        result.append(dict(inner=lo, outer=hi if np.isfinite(hi) else None,
            pa=axis(vec.real,vec.imag) if abs(vec)>0 else None,
            flux_fraction=weight[select].sum()/weight.sum(),
            trace_fraction=trace[select].sum()/trace.sum(),
            projected_quadrupole_fraction=(vec/total).real))
    for col in ("flux_fraction", "trace_fraction", "projected_quadrupole_fraction"):
        check(sum(d[col] for d in result[:4]), 1., atol=1.e-12)
    return result


def fixture():
    for pa in (0., 42., 61., 145.):
        v = 4+.8*np.cos(2*(THETA-np.deg2rad(pa)))+.2*np.sin(4*THETA)+.2*np.sin(THETA)
        v = np.tile(v, (16,1))
        v[:, 19:36] = np.nan
        result = orientation(v)
        check(offset(result["pa"], pa), 0., atol=1.e-10)
        check(result["fractional_amplitude"], .2, atol=1.e-12)
        v[:, :90] = np.nan
        assert "pa" not in orientation(v)
    assert "pa" not in orientation(np.ones((16,360)))


def main(root, inputs, parent):
    fixture()
    target, = (row for row in read(inputs/"targets.csv") if row["id"]=="J0331-51")
    photo, = (row for row in read(inputs/"photometry.csv") if row["object"]=="IC1954")
    survey = SkyCoord(target["ra"], target["dec"], unit=(u.hourangle, u.deg))
    s4g = root/"dr3_s4g"
    infrared, *_ = stars(s4g, photo, float(target["distance_mpc"]), restore_edges=True)
    centres = {"survey":survey, "s4g":infrared}
    grids = {k:sky_grid(v) for k,v in centres.items()}
    reference, = json.loads(parent.read_text())
    ir = reference["geometries"]["infrared_geometry"]
    check(ir["pa_deg"], float(photo["pa1_25p5"])%180)
    image, hdr = read_image(s4g/"IC1954.phot.1.fits")
    mask, _ = read_image(s4g/"IC1954.1.final_mask.fits")
    good = (mask==0)&(image!=0)&np.isfinite(image)
    fields = {k:{"stars":brightness(image-float(photo["sky1"]), good, fits_linear_wcs(hdr), sky)}
              for k, sky in grids.items()}
    output = {}
    for name, table in (("r05","files.csv"), ("r00","ic1954_r00.csv")):
        records = {row["fits_name"]:row for row in read(inputs/table) if row["id"]==target["id"]}
        img, labels, pb, header, wcs = open_registered_images(root/("dr3_"+name)/target["id"],
                                                             records, name+"_t00")
        valid = np.isfinite(pb)&(pb>0)
        positive = np.isfinite(img)&(img>0)&valid
        source, _ = source_at_centres(labels, positive, wcs, (survey, infrared), header["BMAJ"]*3600)
        selected = (labels==source)
        signed = np.where(selected&np.isfinite(img)&valid, img, 0.)
        support, q, pa, fraction = geometry(np.maximum(signed, 0.), wcs, survey)
        if name=="r05":
            base = reference["geometries"]["hi_geometry"]
            check([q, pa], [base["q"], base["pa_deg"]], atol=1.e-9, rtol=0)
        output[name] = dict(global_pa=pa, global_q=q, component_flux_fraction=fraction,
                            moments=moments(np.where(support, signed, 0.), wcs, survey, pa, q))
        print(name, "global", pa, q, "outside 104", output[name]["moments"][-2], flush=True)
        for key, sky in grids.items():
            fields[key][name] = brightness(signed, valid, wcs, sky)
            fields[key][name+"_positive"] = brightness(np.maximum(signed, 0.), valid, wcs, sky)
            fields[key][name+"_support"] = brightness(selected.astype(float), valid, wcs, sky)
    records = []
    for key, samples in fields.items():
        for i, radius in enumerate(RINGS):
            record = dict(origin=key, radius=radius)
            for name, a in samples.items():
                if name.endswith("_support"):
                    record[name]=float(np.nanmean(a[i]))
                else:
                    record[name]=orientation(a[i])
            records.append(record)
            def show(name):
                d=record[name]
                return "%.2f/%.3f"%(d["pa"],d["fractional_amplitude"]) if "pa" in d else "NA"
            print(key, int(radius), *(show(n) for n in ("stars","r00","r05")),
                  "mask", round(record["r00_support"],3), round(record["r05_support"],3))
    Path("shape.json").write_text(json.dumps(dict(images=output, sectors=records,
        scope="Projected brightness moments and circular sky annuli only. No velocity or dynamical axis."),
        indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
