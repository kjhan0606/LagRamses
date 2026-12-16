"""Evaluate the actual beam and opposing-ray support on registered WALLABY moment-zero maps."""
import argparse
import csv
import hashlib
from itertools import product
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import label

from rar_wallaby_dr2_screen import read

RADII = np.array([40., 72., 104.])
PHI = np.arange(-5, 6) * np.pi / 32
RAYS = np.stack((np.cos(PHI), np.sin(PHI)), axis=1)


def axes(pa):
    angle = np.deg2rad(pa)
    return np.array([[np.sin(angle), np.cos(angle)], [np.cos(angle), -np.sin(angle)]])


def beam_width(major, minor, angle, pa, q):
    sky_beam = axes(angle).T @ np.diag([major**2, minor**2]) @ axes(angle)
    sky_to_disc = np.diag([1., 1. / q]) @ axes(pa)
    disc_beam = sky_to_disc @ sky_beam @ sky_to_disc.T
    widths = np.sqrt(np.einsum("ni,ij,nj->n", RAYS, disc_beam, RAYS))
    return widths, np.sqrt(np.linalg.eigvalsh(disc_beam)[-1])


def ray_support(component, wcs, centre, q, pa):
    disc_to_sky = axes(pa).T @ np.diag([1., q])
    vectors = RAYS @ disc_to_sky.T
    points = RADII[:, None, None] * np.concatenate([vectors, -vectors])[None, :, :]
    world = SkyCoord(points[:, :, 0] * u.arcsec, points[:, :, 1] * u.arcsec, frame=centre.skyoffset_frame())
    x, y = np.rint(wcs.world_to_pixel(world)).astype(int)
    ok = (x >= 0) & (x < component.shape[1]) & (y >= 0) & (y < component.shape[0])
    covered = np.zeros(ok.shape, dtype=bool)
    covered[ok] = component[y[ok], x[ok]]
    return covered[:, :len(PHI)] & covered[:, len(PHI):]


def geometry(image, wcs, sky_centre):
    positive = np.isfinite(image) & (image > 0)
    partition, count = label(positive)
    if count == 0:
        raise ValueError("No connected positive emission")
    power = np.bincount(partition[positive], weights=image[positive])
    power[0] = 0
    component = partition == np.argmax(power)
    y, x = np.where(component)
    sky = wcs.pixel_to_world(x, y).transform_to(sky_centre.skyoffset_frame())
    xy = np.stack((sky.lon.arcsec, sky.lat.arcsec), axis=1)
    weights = image[component].astype(float)
    xy -= np.average(xy, axis=0, weights=weights)
    values, vectors = np.linalg.eigh((xy.T * weights) @ xy / weights.sum())
    if not 0 < values[0] <= values[1]:
        raise ValueError("Invalid intensity covariance")
    minor_to_major = np.sqrt(values[0] / values[1])
    pa = np.rad2deg(np.arctan2(*vectors[:, 1])) % 180.
    return component, minor_to_major, pa, power.max() / power.sum()


def main(screen, manifest, input_dir, s4g):
    source_by_name = {r["name"]: r for r in read(screen) if r["review_moment0"] == "1"}
    counterparts = {r["object"]: r for r in read(s4g)}
    maps = read(manifest)
    if len(maps) != len(source_by_name) or set(source_by_name) != {r["name"] for r in maps}:
        raise ValueError("The manifest and registered candidate set differ")
    np.testing.assert_allclose(beam_width(12., 8., 27., 27., .5)[1], 16., rtol=1.e-13)
    np.testing.assert_allclose(beam_width(12., 8., 27., 27., .5)[0][5], 12., rtol=1.e-13)
    rows, summary = [], []
    for m in maps:
        source = source_by_name[m["name"]]
        path = input_dir / m["file"]
        if not path.name.endswith("_mom0.fits") or path.stat().st_size != int(m["bytes"]):
            raise ValueError(f"Unexpected input product {path}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != m["sha256"]:
            raise ValueError(f"Invalid checksum for {path}")
        image, header = fits.getdata(path, header=True)
        image = image.squeeze()
        wcs = WCS(header).celestial
        if image.ndim != 2 or wcs.pixel_n_dim != 2:
            raise ValueError(f"Expected a celestial intensity map in {path}")
        obj = counterparts[m["s4g"]]
        hi = SkyCoord(float(source["ra"]) * u.deg, float(source["dec"]) * u.deg)
        stars = SkyCoord(float(obj["ra"]) * u.deg, float(obj["dec"]) * u.deg)
        component, q0, pa0, component_share = geometry(image, wcs, hi)
        major, minor = [3600. * float(header[key]) for key in ("BMAJ", "BMIN")]
        angle = float(header["BPA"])
        if not np.isfinite([major, minor, angle]).all() or not 0 < minor <= major:
            raise ValueError(f"Invalid beam in {path}")
        cases = []
        for (centre_name, centre), dq, dpa in product(
            (("H_I_catalogue", hi), ("S4G", stars)), (-.05, 0., .05), (-5., 0., 5.)
        ):
            q, pa = min(q0 + dq, 1.), (pa0 + dpa) % 180.
            if q <= 0:
                raise ValueError(f"Axis ratio leaves the allowed range in {path}")
            widths, worst = beam_width(major, minor, angle, pa, q)
            support = ray_support(component, wcs, centre, q, pa)
            count = np.count_nonzero(support, axis=1)
            worst_ray = widths.max()
            cases.append(dict(name=m["name"], centre=centre_name, dq=dq, dpa_deg=dpa, q=q,
                              pa_deg=pa, support_40=int(count[0]), support_72=int(count[1]),
                              support_104=int(count[2]), max_ray_fwhm_arcsec=worst_ray,
                              max_disc_fwhm_arcsec=worst, one_beam=int(support.all() and worst_ray <= 32.),
                              two_beams=int(support.all() and 2 * worst_ray <= 32.)))
        nominal = [case for case in cases if case["dq"] == 0 and case["dpa_deg"] == 0]
        summary.append(dict(name=m["name"], s4g=m["s4g"], beam_major_arcsec=major, beam_minor_arcsec=minor,
                            beam_pa_deg=angle, hi_q=q0, hi_pa_deg=pa0, component_flux_fraction=component_share,
                            scenarios=len(cases), one_beam=sum(c["one_beam"] for c in cases),
                            two_beams=sum(c["two_beams"] for c in cases),
                            two_beams_nominal_centres=sum(c["two_beams"] for c in nominal)))
        rows.extend(cases)
    for name, records in (("geometry", rows), ("summary", summary)):
        with Path(f"{name}.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, list(records[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("screen", "manifest", "input_dir", "s4g"):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    main(args.screen, args.manifest, args.input_dir, args.s4g)
