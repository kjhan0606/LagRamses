"""Check the Group 434 z99 direct GRAFIC lookup against full input extrema."""
import json
import math
from pathlib import Path
import sys

from lcdm_compare_start_density_floors import initial_leaves
from lcdm_g434_density_floor_summary import LEVELS


def compare(raw, reader, leaves):
    if (raw["initial_redshift"] != 99 or raw["candidate_group"] != 434
            or reader["status"] != "detailed"
            or not math.isclose(reader["cosmology"]["initial_aexp"], .01, rel_tol=5e-4)
            or [r["level"] for r in reader["levels"]] != list(LEVELS)):
        raise ValueError("Wrong density report or starting epoch")
    rows = []
    for r in reader["levels"]:
        level = r["level"]
        data = raw["levels"][str(level)]
        full = data["fields"]["ic_deltab"]
        marked = data["refmap_marked_fields"]["ic_deltab"]
        # Direct lookup, no interpolation. ES16.8 log rounding and the default
        # real 0.1 literal in the pinned Fortran floor allow small discrepancies.
        if r["dfact"] != 1 or not math.isclose(r["floor"], .1*.0493017/.315, rel_tol=2e-6):
            raise ValueError("Unexpected growth or gas normalization")
        minimum = r["minimum"] / (10*r["floor"]) - 1
        if not full["min"]-2e-6 <= minimum <= full["max"]+2e-6:
            raise ValueError(f"Reader minimum outside full GRAFIC range at L{level}")
        if level == 8 and abs(minimum-full["min"]) > 2e-6:
            raise ValueError("Base grid missed the full density minimum")
        if (r["leaf_floored"] > leaves[level]
                or (full["delta_le_minus_one_count"] == 0 and r["active_nonpositive"])
                or (full["below_tenth_background_count"] == 0 and r["active_floored"])):
            raise ValueError(f"Inconsistent density corrections at L{level}")
        if level == 12 and any(r["active_"+k] != r["leaf_"+k]
                               for k in ("floored", "nonpositive", "added_mass_code")):
            raise ValueError("Non-leaf correction at the finest level")
        rows.append(dict(level=level, full_min_delta=full["min"], reader_min_delta=minimum,
                         marked_nonpositive=marked["delta_le_minus_one_count"],
                         full_nonpositive=full["delta_le_minus_one_count"],
                         active_nonpositive=r["active_nonpositive"],
                         leaf_nonpositive=r["leaf_nonpositive"], leaves=leaves[level],
                         leaf_positive_below_floor=r["leaf_positive_below_floor"],
                         leaf_added_mass_msun=r["leaf_added_mass_msun"]))
    return dict(levels=rows, scope="Final initialization pass. Marked, active and leaf sets differ. "
                "Extrema cannot establish spatial registration or evolved halo membership.")


if __name__ == "__main__":
    log = Path("run.log").read_text()
    if "Some grid are outside initial conditions sub-volume" in log:
        raise ValueError("Outside GRAFIC patch")
    report = compare(json.loads(Path(sys.argv[1]).read_text()),
                     json.loads(Path("density_floor_summary.json").read_text()),
                     initial_leaves(log, LEVELS))
    print(json.dumps(report, allow_nan=False, indent=2))
