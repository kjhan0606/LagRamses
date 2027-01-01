"""Changes in the escape energy budget at matched G451 density peaks."""
import json
from pathlib import Path
import sys

import numpy as np

from g451_gas_wells import RADII
from g451_well_resolution import SLOTS, match, closed_matches


def budget(row):
    """All energies are specific energies in (km/s)^2 in the accelerating frame."""
    b = min(row["barrier_peculiar_km2_s2"], row["barrier_proper_km2_s2"])
    h = row["centre_enthalpy_km2_s2"]
    k = row["centre_kinetic_km2_s2"]
    if not (np.isfinite([b, h, k]).all() and b >= 0 and h > 0 and k >= 0):
        raise ValueError("Invalid escape energy")
    margin = b - (h + k)
    np.testing.assert_allclose(margin, row["centre_margin_km2_s2"], atol=0, rtol=1.e-12)
    return dict(barrier=b, enthalpy=h, kinetic=k, margin=margin, barrier_over_fluid=b/(h+k),
                central_pass=margin > 0, qualifies=row["qualifies"],
                core_mass_fraction=row["core_mass_fraction"], dilation_over_H=row["core_dilation_over_H"])


def change(before, after):
    """Subtract the budgets before forming ratios so the three signed terms add."""
    pieces = dict(barrier=after["barrier"]-before["barrier"],
                  enthalpy=before["enthalpy"]-after["enthalpy"],
                  kinetic=before["kinetic"]-after["kinetic"])
    delta = after["margin"]-before["margin"]
    scale = max(before["barrier"], after["barrier"], before["enthalpy"]+before["kinetic"],
                after["enthalpy"]+after["kinetic"])
    np.testing.assert_allclose(sum(pieces.values()), delta, atol=1.e-12*scale, rtol=0)
    return dict(margin_change=delta, contributions=pieces, first=before, second=after)


def geometry_only(catalogue):
    # The original matcher selects rows labelled "candidate". Build a
    # separate list of positions and velocities for ALL measurable maxima.
    # Never publish its eligibility flags or change the physical catalogue.
    rows = []
    for peak in catalogue["peaks"]:
        if peak["status"] == "insufficient_coverage":
            continue
        if (peak["status"] not in ("candidate", "below_criterion")
                or tuple(r["half_width_cells"] for r in peak["radii"]) != RADII):
            raise ValueError("Unrecognized aperture or peak classification")
        rows.append(dict(status="candidate", cell_xyz=peak["cell_xyz"],
                         on_common_footprint=peak["on_common_footprint"], radii=peak["radii"]))
    return dict(meta=catalogue["meta"], peaks=rows)


def evaluate(first, second):
    if (first["phase"], second["phase"]) != ("epoch", "z71"):
        raise ValueError("Expected consecutive science epochs")
    shots = (first, second)
    data = [{key: geometry_only(item["samples"][key]) for key in SLOTS} for item in shots]
    out = {}
    for model in "lq":
        keys = (model+"12", model+"13")
        between_levels = [match(d[keys[0]], d[keys[1]]) for d in data]
        between_times = [match(data[0][k], data[1][k], simultaneous=False) for k in keys]
        if not all(item["spacing_within_limit"] for item in between_times):
            raise ValueError("Gap between science outputs exceeds the registered limit")
        sites = closed_matches(*between_levels, *between_times)
        lookup = [{k: {tuple(p["cell_xyz"]): p for p in d[k]["peaks"]} for k in keys} for d in data]
        tracks = []
        for site in sites:
            levels = {}
            for level, key in zip(("low", "high"), keys, strict=True):
                a, b = [table[key][site[tag+"_"+level]] for tag, table in zip(("first", "second"), lookup)]
                levels[key] = [change(budget(x), budget(y)) for x, y in zip(a["radii"], b["radii"], strict=True)]
            shifts = [v["margin_change"] for level in levels.values() for v in level]
            sign = "increased" if min(shifts) > 0 else "decreased" if max(shifts) < 0 else "mixed_or_zero"
            tracks.append(dict(cells=site, by_resolution=levels, sign_across_apertures_and_levels=sign))
        out[model] = dict(
            saved_force_synchronized=all(d[k]["meta"]["synchronized"] for d in data for k in keys),
            common_peak_counts=[{k: sum(p["on_common_footprint"] for p in d[k]["peaks"]) for k in keys}
                                for d in data],
            sites=tracks, status="measured" if tracks else "no_unambiguous_common_track")
    return dict(models=out, units="km^2/s^2 for specific energies", half_widths_cells=RADII,
                common_cells=[item["common_cells"] for item in shots],
                scope="Changes at matched density maxima irrespective of confinement. "
                      "Only wells.json defines candidates. Saved LCDM gravity can lag the gas.")


if __name__ == "__main__":
    previous, current = [json.loads(Path(path).read_text()) for path in sys.argv[1:]]
    print(json.dumps(evaluate(previous, current), allow_nan=False, indent=2))
