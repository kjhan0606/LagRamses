"""Audit stellar and atomic-gas inputs at the fixed imaging windows."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS

from eso_pair_sources import positions, axes, stars
from eso444_mhongoose_hi import load_maps, read_image, HI_MASS_PER_FLUX
from mhongoose_dr3_screen import open_registered_images
from rar_wallaby_mom0_geometry import ALTERNATE, RADII, beam_width, common_symmetric_rays, ray_support, read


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


def co_map(path):
    data, header = read_image(path)
    if header["OBJECT"].strip() != "NGC1672" or header["BUNIT"].strip() != "K km s-1":
        raise ValueError(f"Unexpected molecular map identity or units: {path}")
    return data, WCS(header).celestial


def co_support(files):
    moment, moment_wcs = co_map(files[0])
    uncertainty, uncertainty_wcs = co_map(files[1])
    if moment.shape != uncertainty.shape or moment_wcs.to_header() != uncertainty_wcs.to_header():
        raise ValueError("Molecular intensity and uncertainty grids differ")
    return (
        np.isfinite(moment),
        np.isfinite(moment) & np.isfinite(uncertainty) & (uncertainty > 0),
        moment_wcs,
    )


def measure(root, s4g, target, photo, maps, selection, config, external=None, outer=None):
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
    geometry_trials = [("hi_geometry", hi_pa, hi_q, ()), ("infrared_geometry", optical_pa, optical_q, ())]
    if external is not None:
        pa = float(external["position_angle_deg"]) % 180
        inclination = float(external["inclination_deg"])
        error = float(external["inclination_error_deg"])
        if not 0. < inclination-error <= inclination+error < 90.:
            raise ValueError("External inclination range must lie between 0 and 90 degrees")
        q = np.cos(np.deg2rad(inclination))
        bounds = tuple(np.cos(np.deg2rad([inclination-error, inclination+error])))
        geometry_trials.append(("phangs_geometry", pa, q, bounds))
    trials = {}
    for name, pa, q, bounds in geometry_trials:
        ratios = [min(1., q+dq) for dq in (-0.05, 0., 0.05)] + list(bounds)
        trials[name] = [(origin, ratio, (pa+dpa) % 180)
                        for origin, ratio, dpa in product((survey, centre), ratios, (-5., 0., 5.))]
    radii = RADII
    bar = None
    if outer is not None:
        projected_half_length, bar_pa, co_files = outer
        configurations = [trial for group in trials.values() for trial in group]
        max_bar_radius = 0.
        max_ray_beam = 0.
        for _, q, pa in configurations:
            offset = np.deg2rad(bar_pa-pa)
            max_bar_radius = max(max_bar_radius, projected_half_length
                                 * np.hypot(np.cos(offset), np.sin(offset)/q))
            widths, _ = beam_width(major, minor, angle, pa, q)
            max_ray_beam = max(max_ray_beam, float(widths.max()))
        minimum_radius = max_bar_radius + max_ray_beam
        radii = next((candidate for candidate in ALTERNATE if candidate[0] > minimum_radius), None)
        if radii is None:
            raise ValueError("No registered alternate window is a beam outside the bar")
        co_footprint, co_uncertainty, co_wcs = co_support(co_files)
        bar = dict(projected_half_length_arcsec=projected_half_length, projected_pa_deg=bar_pa,
                   max_deprojected_half_length_arcsec=max_bar_radius,
                   max_ray_beam_arcsec=max_ray_beam, min_inner_radius_arcsec=minimum_radius)
    combined_cases = []
    for name, pa, q, _ in geometry_trials:
        cases = []
        for origin, trial_q, trial_pa in trials[name]:
            widths, _ = beam_width(major, minor, angle, trial_pa, trial_q)
            sampled = ray_support(support, wcs, origin, trial_q, trial_pa, radii)
            cases.append(dict(max_beam=float(widths.max()),
                              support_all_rings="".join(str(int(val)) for val in sampled.all(axis=0))))
        combined_cases.extend(cases)
        supported = common_symmetric_rays(cases)
        rotation = axes(np.rad2deg(np.arccos(q)), pa)
        stellar_r = np.linalg.norm(positions(sky, centre, rotation), axis=0)
        gas_r = np.linalg.norm(positions(gas_sky, centre, rotation), axis=0)
        results[name] = dict(
            pa_deg=pa, q=q, max_beam_arcsec=max(row["max_beam"] for row in cases),
            common_pairs=int(supported.sum()), major_axis=bool(supported[5]),
            coverage_pass=(max(row["max_beam"] for row in cases) <= 16
                           and bool(supported[5]) and int(supported.sum()) >= 7),
            stars_within_radii_msun=[float(stellar_mass[stellar_r <= radius].sum()) for radius in radii],
            atomic_gas_within_radii_msun=[float(gas_flux[gas_r <= radius].sum()*HI_MASS_PER_FLUX*distance**2)
                                          for radius in radii],
        )
    if external is not None:
        mask = common_symmetric_rays(combined_cases)
        width = max(row["max_beam"] for row in combined_cases)
        results["joint_coverage"] = dict(
            max_beam_arcsec=width, common_pairs=int(mask.sum()), major_axis=bool(mask[5]),
            ray_mask=mask.tolist(), coverage_pass=width <= 16 and bool(mask[5]) and int(mask.sum()) >= 7,
        )
    if bar is not None:
        for label, footprint in (("co_mom0_finite", co_footprint), ("co_mom0_and_uncertainty", co_uncertainty)):
            covered = np.stack([ray_support(footprint, co_wcs, origin, q, pa, radii)
                                for origin, q, pa in configurations])
            bar[label] = dict(min_pairs_by_radius=covered.sum(axis=2).min(axis=0).tolist(),
                              max_pairs_by_radius=covered.sum(axis=2).max(axis=0).tolist(),
                              common_pairs=int(covered.all(axis=(0, 1)).sum()))
    return dict(
        id=key, galaxy=photo["object"], radii_arcsec=radii.tolist(),
        **({"bar": bar} if bar is not None else {}),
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
    cli.add_argument("--external-geometry", type=Path)
    cli.add_argument("--ngc1672-outer-co", type=Path, nargs=2, metavar=("MOM0", "EMOM0"))
    args = cli.parse_args()
    manifest = read(args.manifest)
    registered_ids = {r["id"] for r in manifest}
    candidates = {r["s4g"]: r for r in read(args.selected)
                  if r["id"] in registered_ids and int(r["independent_imaging_candidate"])
                  and int(r["middle"]) == 72}
    external = {r["object"]: r for r in read(args.external_geometry)} if args.external_geometry else {}
    if args.external_geometry:
        if not external or not external.keys() <= candidates.keys():
            raise ValueError("External geometry must correspond to a registered candidate")
        candidates = {name: candidates[name] for name in external}
    photo = [r for r in read(args.photometry) if r["object"] in candidates]
    if not candidates or set(candidates) != {r["object"] for r in photo}:
        raise ValueError("S4G counterparts differ from the fixed-window sample")
    if args.config == "r00_t00" and {r["id"] for r in candidates.values()} != registered_ids:
        raise ValueError("High-resolution input has no registered candidate window")
    outer = None
    if args.ngc1672_outer_co:
        if set(candidates) != {"NGC1672"} or not external:
            raise ValueError("The bar aperture rule applies to the registered NGC 1672 geometries")
        outer = (72., 96., args.ngc1672_outer_co)
    targets = {r["id"]: r for r in read(args.targets)}
    results = []
    for row in photo:
        selection = candidates[row["object"]]
        target = targets[selection["id"]]
        maps = {r["fits_name"]: r for r in manifest if r["id"] == target["id"]}
        result = measure(args.input_dir, args.s4g, target, row, maps, selection, args.config,
                         external.get(row["object"]), outer)
        if outer and not any(r["id"] == target["id"] and int(r["middle"]) == result["radii_arcsec"][1]
                             and int(r["independent_imaging_candidate"]) for r in read(args.selected)):
            raise ValueError("Selected outer window did not pass the original imaging screen")
        results.append(result)
    with args.output.open("x") as stream:
        json.dump(results, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
