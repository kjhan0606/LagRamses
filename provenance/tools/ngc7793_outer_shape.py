"""Measure NGC 7793 outer velocity-shape agreement with one free speed normalization."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from ngc2403_cpu512_radial_holdout import sha256


RESULTS = Path(__file__).resolve().parents[1] / "results"


def shape_fit(model, observed, errors):
    """Smallest common error-bar multiplier for which one scaled curve fits all rings."""
    model, observed, errors = (np.asarray(x, dtype=float) for x in (model, observed, errors))
    if model.ndim != 1 or len(model) < 2 or observed.shape != model.shape or errors.shape != model.shape:
        raise ValueError("Expected matching one-dimensional ring samples")
    if any(np.any(~np.isfinite(x)) or np.any(x <= 0) for x in (model, observed, errors)):
        raise ValueError("Expected finite positive speeds and errors")
    centre, width = observed/model, errors/model
    separation = (centre[:, None] - centre[None, :]) / (width[:, None] + width[None, :])
    i, j = np.unravel_index(np.argmax(separation), separation.shape)
    factor = separation[i, j]
    scale = centre[i] - factor*width[i]
    np.testing.assert_allclose(np.max(np.abs(scale*model-observed)/errors), factor, rtol=1e-11, atol=1e-12)
    return factor, scale, i, j


def indices(grid, wanted):
    grid = np.asarray(grid)
    if np.any(np.diff(grid) <= 0):
        raise ValueError("Expected unique increasing angular rings")
    ix = np.searchsorted(grid, wanted)
    if np.any(ix >= len(grid)) or not np.array_equal(grid[ix], wanted):
        raise ValueError("Missing common ring")
    return ix


def measurements():
    directory = RESULTS / "ngc7793_photometric_halo_20261203"
    halo_file = directory / "summary.json"
    halo = json.loads(halo_file.read_text())
    sensitivity = json.loads((directory / "force_sensitivity.json").read_text())
    holdout_file = RESULTS / "ngc7793_outer_holdout_20261203/summary.json"
    things_file = RESULTS / "ngc7793_things_outer_20261203/summary.json"
    if (sensitivity["inputs_sha256"]["photometric_summary"] != sha256(halo_file)
            or halo["inputs_sha256"]["outer_holdout"] != sha256(holdout_file)
            or halo["inputs_sha256"]["things_check"] != sha256(things_file)):
        raise ValueError("Velocity and force products do not match the photometric comparison")
    holdout = json.loads(holdout_file.read_text())["holdout"]
    things = json.loads(things_file.read_text())
    angles = np.asarray(things["common_angles_arcsec"])
    np.testing.assert_array_equal(angles, [240, 270, 300, 390])
    outer = halo["outer_angles_arcsec"]
    np.testing.assert_array_equal(outer, sensitivity["outer_angles_arcsec"])
    np.testing.assert_array_equal(outer, holdout["angles_arcsec"])
    sample = indices(outer, angles)
    tracers = {name: (np.asarray(row["speed_km_s"])[sample], np.asarray(row["error_km_s"])[sample])
               for name, row in holdout["observations"].items()}
    curve = things["digitized_things_curve"]
    shared = indices(curve["radius_arcsec"], angles)
    tracers["THINGS"] = (np.asarray(curve["speed_km_s"])[shared], np.asarray(curve["plotted_error_km_s"])[shared])

    def rows(group, model_name, model, **settings):
        speed = np.asarray(model["speed_km_s"])[sample]
        for tracer, (obs, err) in tracers.items():
            factor, scale, i, j = shape_fit(speed, obs, err)
            yield dict(group=group, model=model_name, stellar_ml=settings.get("ml", 0.5),
                       halo_anchor=settings.get("anchor", ""), stellar_offset_dex=settings.get("ds", ""),
                       concentration_offset_dex=settings.get("dc", ""), mesh=settings.get("mesh", ""),
                       tracer=tracer, min_error_multiplier=factor, optimal_speed_scale=scale,
                       limiting_lower_ring_arcsec=angles[i], limiting_upper_ring_arcsec=angles[j])

    for anchor, cases in halo["nfw_plus_baryons"].items():
        for case in cases:
            yield from rows("halo offsets", "baryons + NFW", case, anchor=anchor,
                            ds=case["stellar_offset_dex"], dc=case["concentration_offset_dex"])
    for ml, models in sensitivity["stellar_mass_to_light"].items():
        for name, model in models.items():
            if name == "qumond":
                yield from rows("stellar normalization", "QUMOND", model, ml=float(ml))
            else:
                yield from rows("stellar normalization", "baryons + NFW", model, ml=float(ml), anchor=name, ds=0, dc=0)
    for mesh, curve in sensitivity["grid_controls"].items():
        yield from rows("QUMOND grid", "QUMOND", curve, mesh=mesh)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = list(measurements())
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
