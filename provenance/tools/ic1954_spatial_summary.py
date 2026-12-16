"""Measure the independent effects of cell width, box width and centre subtraction."""
import argparse
import json
from pathlib import Path

import numpy as np

from ic1954_blind_summary import read, interval, difference

CASES = {"reference": (512, 64.), "fine": (768, 64.), "wide": (768, 96.)}
FRAMES = ("raw_inward_ms2", "relative_inward_ms2")


def read_force(path):
    cubes = {}
    for row in read(path):
        geom = (row["origin"], row["geometry"], row["model"])
        setup = int(row["mesh"]), float(row["box_kpc"])
        ring = int(row["radius_arcsec"])
        key = geom, setup, int(row["pair"])
        cube = cubes.setdefault(key, {})
        index = ring, row["side"]
        if index in cube:
            raise ValueError(f"Duplicate ray sample {key} {index}")
        cube[index] = row
    return cubes


def as_array(rows, frame):
    if set(rows) != {(radius, side) for radius in (40, 72, 104) for side in ("+", "-")}:
        raise ValueError("Incomplete opposing-ray triple")
    return np.array([[float(rows[radius, side][frame]) for side in ("+", "-")]
                     for radius in (40, 72, 104)])


def worst_mismatch(three_rings):
    if (three_rings <= 0).any():
        return None
    return float(np.max(np.abs(np.diff(np.log10(three_rings), axis=1))))


def check_prediction_replay(predictions, baseline):
    def index(path, spatial):
        rows = {}
        for row in read(path):
            if int(row["mesh"]) != 512 or float(row["co_factor"]) != 1.:
                continue
            if spatial and float(row["box_kpc"]) != 64.:
                continue
            key = tuple(row[item] for item in ("origin", "geometry", "model",
                                              "stellar_relation_offset_dex", "concentration_offset_dex"))
            if key in rows:
                raise ValueError(f"Duplicate replay case {key}")
            rows[key] = row
        return rows
    new, old = index(predictions, True), index(baseline, False)
    if len(old) != 80 or new.keys() != old.keys():
        raise ValueError("Missing baseline model replays")
    for key in old:
        for metric in ("bend_kms", "bend_dex", "min_sample_ms2"):
            a, b = new[key][metric], old[key][metric]
            if a and b:
                np.testing.assert_allclose(float(a), float(b), atol=0, rtol=1e-10)
            elif a != b:
                raise ValueError(f"Replay changed the force sign for {key}")


def compare(parent, baseline):
    check_prediction_replay(parent / "predictions.csv", baseline / "predictions.csv")
    cubes = read_force(parent / "signed_forces.csv")
    predictions = read(parent / "predictions.csv")
    summary = []
    diagnostics = []
    for geom in sorted({key[0][:2] for key in cubes}):
        group = geom + ("newton",)
        pairs = sorted({key[2] for key in cubes if key[0] == group})
        if len(pairs) != 9:
            raise ValueError("Unexpected number of common opposing ray pairs")
        for model in ("newton", "qumond"):
            work = geom + (model,)
            for pair in pairs:
                arrays = {}
                for case, setup in CASES.items():
                    rows = cubes[work, setup, pair]
                    raw, relative = (as_array(rows, frame) for frame in FRAMES)
                    # A spatially constant frame acceleration adds opposite
                    # radial contributions, independent of radius.
                    delta = relative - raw
                    np.testing.assert_allclose(delta[:, 0], delta[0, 0], rtol=1e-10, atol=1e-24)
                    np.testing.assert_allclose(delta[:, 0], -delta[:, 1], rtol=1e-10, atol=1e-24)
                    arrays[case] = (raw, relative, delta)
                sample = dict(origin=geom[0], geometry=geom[1], model=model, pair=pair)
                for case, (raw, relative, delta) in arrays.items():
                    sample[f"{case}_mismatch_raw_dex"] = worst_mismatch(raw)
                    sample[f"{case}_mismatch_relative_dex"] = worst_mismatch(relative)
                    sample[f"{case}_centre_projection_positive_ms2"] = float(delta[0, 0])
                for test in ("fine", "wide"):
                    for index, name in enumerate(("raw", "relative", "centre")):
                        sample[f"{test}_max_force_change_{name}_ms2"] = float(
                            np.max(np.abs(arrays[test][index] - arrays["reference"][index])))
                    raw_delta = arrays[test][0] - arrays["reference"][0]
                    centre_delta = arrays[test][2] - arrays["reference"][2]
                    sample[f"{test}_force_change_rms_raw_ms2"] = float(np.sqrt(np.mean(raw_delta**2)))
                    sample[f"{test}_force_change_rms_centre_ms2"] = float(np.sqrt(np.mean(centre_delta**2)))
                diagnostics.append(sample)

        row = dict(origin=geom[0], geometry=geom[1])
        newton = [d for d in diagnostics if (d["origin"], d["geometry"], d["model"]) == group]
        for threshold in (.03, .05):
            for frame in ("raw", "relative"):
                sets = {}
                for case in CASES:
                    sets[case] = {d["pair"] for d in newton
                                  if d[f"{case}_mismatch_{frame}_dex"] is not None
                                  and d[f"{case}_mismatch_{frame}_dex"] <= threshold}
                name = f"matched_{frame}_{round(100*threshold):03}"
                row[name] = {case: sorted(found) for case, found in sets.items()}
                row[name]["common"] = sorted(set.intersection(*sets.values()))
        for case, (mesh, box) in CASES.items():
            models = {model: interval([float(p["bend_kms"]) for p in predictions
                                       if (p["origin"], p["geometry"]) == geom and p["model"] == model
                                       and int(p["mesh"]) == mesh and float(p["box_kpc"]) == box
                                       and p["bend_kms"]])
                      for model in ("qumond", "nfw", "dc14")}
            row[case] = dict(bend_kms=models, q_minus_nfw_kms=difference(models["qumond"], models["nfw"]),
                             q_minus_dc14_kms=difference(models["qumond"], models["dc14"]))
        summary.append(row)
    if len(summary) != 4:
        raise ValueError("Expected two centres and two deprojections")
    return dict(geometry=summary, signed_ray_statistics=diagnostics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "baseline", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    result = compare(args.parent, args.baseline)
    with args.output.open("x") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")
