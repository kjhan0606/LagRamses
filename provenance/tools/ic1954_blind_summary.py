"""Test whether the fixed IC 1954 bend survives the registered variations."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def key(row):
    return row["origin"], row["geometry"], int(row["mesh"]), float(row["co_factor"])


def interval(values):
    return [float(min(values)), float(max(values))] if values else None


def difference(a, b):
    return [a[0] - b[1], a[1] - b[0]] if a is not None and b is not None else None


def signs(gaps):
    if not gaps or any(gap is None for gap in gaps):
        return "undefined"
    both = [d for gap in gaps for d in gap]
    if min(both) > 0:
        return "positive"
    if max(both) < 0:
        return "negative"
    return "overlaps_zero"


def analyze(parent):
    fields = {}
    for row in read(parent / "predictions.csv"):
        identity = (row["model"], float(row["stellar_relation_offset_dex"]), float(row["concentration_offset_dex"]))
        models = fields.setdefault(key(row), {})
        if identity in models:
            raise ValueError(f"Duplicate scenario {identity}")
        models[identity] = row
    matches = {}
    for row in read(parent / "matching.csv"):
        pair = int(row["pair"])
        data = matches.setdefault(key(row), {})
        if pair in data:
            raise ValueError(f"Duplicate pair {pair}")
        data[pair] = row
    if len(fields) != 20 or fields.keys() != matches.keys():
        raise ValueError("Missing prediction or matching cases")
    by_geometry, matched = [], []
    for geometry in sorted({k[:2] for k in fields}):
        cases = {k[2:]: rows for k, rows in fields.items() if k[:2] == geometry}
        fine = cases[512, 1.]
        coarse = cases[256, 1.]
        supported = matches[geometry + (512, 1.)]
        if fine.keys() != coarse.keys():
            raise ValueError(f"Halo subset changes with resolution in {geometry}")
        info = {}
        for metric in ("bend_kms", "bend_dex"):
            model_bend = {}
            for model in ("qumond", "nfw", "dc14"):
                def values(rows):
                    return [float(row[metric]) for (name, _, _), row in rows.items()
                            if name == model and row[metric]]
                n, f = values(coarse), values(fine)
                # Same ordered model identities were checked above. Calculate
                # convergence only when every selected prediction is defined.
                expected = sum(identity[0] == model for identity in fine)
                model_bend[model] = dict(
                    n_defined_512=len(f), n_model=expected, nominal_512=interval(f),
                    co_values_512={str(scale): interval(values(cases[512, scale]))
                                   for scale in (0., .5, 1., 2.)},
                    max_resolution_change=float(np.max(np.abs(np.array(f) - n)))
                    if len(f) == len(n) == expected and expected else None,
                )
            q = model_bend["qumond"]
            gaps = {}
            for model in ("nfw", "dc14"):
                other = model_bend[model]
                nominal = difference(q["nominal_512"], other["nominal_512"])
                co_gaps = {scale: difference(bounds, other["co_values_512"][scale])
                           for scale, bounds in q["co_values_512"].items()}
                numerical = q["max_resolution_change"], other["max_resolution_change"]
                # Sum the observed changes as a conservative sensitivity
                # estimate, without interpreting them as an error bound.
                sensitivity = sum(numerical) if None not in numerical else None
                widened = ([nominal[0] - sensitivity, nominal[1] + sensitivity]
                           if nominal is not None and sensitivity is not None else None)
                gaps[model] = dict(nominal_gap=nominal, numerical_sensitivity=sensitivity,
                                   gap_with_observed_grid_change=widened,
                                   co_gaps=co_gaps, co_gap_sign=signs(list(co_gaps.values())))
            info[metric] = dict(models=model_bend, qumond_minus_halo=gaps)
        info.update(origin=geometry[0], geometry=geometry[1],
                    common_pairs=len(supported),
                    matched_nominal_003=sum(row["pass_003"] == "True" for row in supported.values()),
                    matched_nominal_005=sum(row["pass_005"] == "True" for row in supported.values()),
                    surviving_both_grids_003=sum(all(matches[geometry + (mesh, 1.)][pair]["pass_003"] == "True"
                                                     for mesh in (256, 512)) for pair in supported),
                    surviving_both_grids_005=sum(all(matches[geometry + (mesh, 1.)][pair]["pass_005"] == "True"
                                                     for mesh in (256, 512)) for pair in supported),
                    non_inward_pairs=sum(row["inward_at_all_samples"] != "True" for row in supported.values()))
        by_geometry.append(info)
        for pair, match in supported.items():
            if match["pass_005"] != "True":
                continue
            column = f"odd_bend_pair_{pair}_dex"
            q = fine[("qumond", 0., 0.)][column]
            halo = {name: interval([float(row[column]) for (model, _, _), row in fine.items()
                                    if model == name and row[column]]) for name in ("nfw", "dc14")}
            matched.append(dict(origin=geometry[0], geometry=geometry[1], pair=pair,
                                azimuth_deg=float(match["azimuth_deg"]),
                                max_baryon_mismatch_dex=float(match["max_baryon_mismatch_dex"]),
                                qumond_odd_dex=float(q) if q else None, halo_odd_dex=halo))
    return dict(cases=len(fields), source=json.loads((parent / "report.json").read_text()),
                geometry=by_geometry, matched_odd=matched)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.output.open("x") as handle:
        json.dump(analyze(args.parent), handle, indent=2, allow_nan=False)
        handle.write("\n")
