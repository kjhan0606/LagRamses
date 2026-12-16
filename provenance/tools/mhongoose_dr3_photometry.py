"""Audit stellar and atomic-gas inputs at the fixed imaging windows."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord

from eso_pair_sources import positions, axes, stars
from eso444_mhongoose_hi import load_maps, HI_MASS_PER_FLUX
from mhongoose_dr3_screen import open_registered_images
from rar_wallaby_mom0_geometry import RADII, beam_width, common_symmetric_rays, ray_support, read


def source_at_centres(labels, positive, wcs, centres, major):
    y, x = np.nonzero(positive & (labels > 0))
    sky = wcs.pixel_to_world(x, y)
    matches = []
    for centre in centres:
        distance = sky.separation(centre).arcsec
        nearest = distance.argmin()
        matches.append((int(labels[y[nearest], x[nearest]]), float(distance[nearest])))
    if matches[0][0] != matches[1][0] or max(distance for _, distance in matches) > major:
        raise ValueError("Survey and stellar centres do not match one detected H I source within one beam")
    return matches[0][0], [distance for _, distance in matches]


def measure(root, s4g, target, photo, maps, selection, config):
    key = target["id"]
    distance = float(target["distance_mpc"])
    survey = SkyCoord(target["ra"], target["dec"], unit=(u.hourangle, u.deg), frame="icrs")
    centre, sky, stellar_mass, audit = stars(s4g, photo, distance, restore_edges=True)
    image, labels, beam, header, wcs = open_registered_images(root / key, maps, config)
    major, minor = [3600 * float(header[k]) for k in ("BMAJ", "BMIN")]
    positive = np.isfinite(image) & (image > 0) & np.isfinite(beam) & (beam > 0)
    source, offsets = source_at_centres(labels, positive, wcs, (survey, centre), major)
    if config == "r05_t00" and source != int(selection["source"]):
        raise ValueError(f"Matched source differs from the fixed-window selection for {key}")
    support = (labels == source) & positive
    gas_sky, gas_flux, gas = load_maps(root / key, config, distance_mpc=distance, source_label=source)
    hi_pa, hi_q = float(selection["pa_deg"]), float(selection["q"])
    optical_pa = float(photo["pa1_25p5"]) % 180
    optical_q = 1 - float(photo["ellip1_25p5"])
    angle = float(header["BPA"])
    results = {}
    for name, pa, q in (("hi_geometry", hi_pa, hi_q), ("infrared_geometry", optical_pa, optical_q)):
        cases = []
        for origin, dq, dpa in product((survey, centre), (-0.05, 0., 0.05), (-5., 0., 5.)):
            trial_q = min(1., q + dq)
            trial_pa = (pa + dpa) % 180
            widths, _ = beam_width(major, minor, angle, trial_pa, trial_q)
            sampled = ray_support(support, wcs, origin, trial_q, trial_pa, RADII)
            cases.append(dict(max_beam=float(widths.max()),
                              support_all_rings="".join(str(int(val)) for val in sampled.all(axis=0))))
        supported = common_symmetric_rays(cases)
        rotation = axes(np.rad2deg(np.arccos(q)), pa)
        stellar_r = np.linalg.norm(positions(sky, centre, rotation), axis=0)
        gas_r = np.linalg.norm(positions(gas_sky, centre, rotation), axis=0)
        results[name] = dict(
            pa_deg=pa, q=q, max_beam_arcsec=max(row["max_beam"] for row in cases),
            common_pairs=int(supported.sum()), major_axis=bool(supported[5]),
            coverage_pass=(max(row["max_beam"] for row in cases) <= 16
                           and bool(supported[5]) and int(supported.sum()) >= 7),
            stars_within_radii_msun=[float(stellar_mass[stellar_r <= radius].sum()) for radius in RADII],
            atomic_gas_within_radii_msun=[float(gas_flux[gas_r <= radius].sum()*HI_MASS_PER_FLUX*distance**2)
                                          for radius in RADII],
        )
    return dict(
        id=key, galaxy=photo["object"], radii_arcsec=RADII.tolist(),
        projected_axis_angle_difference_deg=abs((optical_pa - hi_pa + 90.) % 180 - 90.),
        centre_difference_arcsec=float(survey.separation(centre).arcsec),
        survey_and_stellar_source_offsets_arcsec=offsets,
        stellar_mass_to_light=0.5, stellar=audit, hi=gas, geometries=results,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("input_dir", "s4g", "manifest", "targets", "photometry", "selected", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--config", choices=("r05_t00", "r00_t00"), default="r05_t00")
    args = cli.parse_args()
    manifest = read(args.manifest)
    registered_ids = {r["id"] for r in manifest}
    candidates = {r["s4g"]: r for r in read(args.selected)
                  if r["id"] in registered_ids and int(r["independent_imaging_candidate"])
                  and int(r["middle"]) == 72}
    photo = [r for r in read(args.photometry) if r["object"] in candidates]
    if not candidates or set(candidates) != {r["object"] for r in photo}:
        raise ValueError("S4G counterparts differ from the fixed-window sample")
    if args.config == "r00_t00" and {r["id"] for r in candidates.values()} != registered_ids:
        raise ValueError("High-resolution input has no registered candidate window")
    targets = {r["id"]: r for r in read(args.targets)}
    results = []
    for row in photo:
        selection = candidates[row["object"]]
        target = targets[selection["id"]]
        maps = {r["fits_name"]: r for r in manifest if r["id"] == target["id"]}
        results.append(measure(args.input_dir, args.s4g, target, row, maps, selection, args.config))
    with args.output.open("x") as stream:
        json.dump(results, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
