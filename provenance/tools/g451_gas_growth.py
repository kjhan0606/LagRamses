"""Net gas mass changes in the same comoving G451 volume, from z=99 to the first output."""
import csv
import gzip
import json
import math
from pathlib import Path


EPOCH = 0.011699877790578905
COUNT = 2015
SIDES = {"l": "left", "q": "right"}
WRITERS = {"l": (1914121, 1915476), "q": (1914122, 1915477)}
BASE = Path("/gpfs/kjhan/RAR_QUMOND")
SEED = BASE/"initial_conditions/g451_l13_ic_pair_1912083"


def read(path):
    return json.loads(Path(path).read_text())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_registration(points, cells, shift):
    """Reproduce the periodic translation made when measuring the two IC fields."""
    with gzip.open(cells, "rt") as stream:
        sample = [tuple(int(row[k]) for k in ("ix", "iy", "iz")) for row in csv.DictReader(stream)]
    initial = []
    for line in points.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        xyz = [256 * float(x) for x in line.split()]
        require(len(xyz) == 3 and all(abs(x % 1 - .5) < 1.e-8 for x in xyz), "not cell centres")
        initial.append(tuple((math.floor(x)+s) % 256 for x, s in zip(xyz, shift, strict=True)))
    require(len(set(sample)) == len(sample) == COUNT and sorted(initial) == sorted(sample),
            "initial and evolved volumes differ")


def verify_fields():
    """Compare the density digests recorded by the IC measurement and the hydro reader."""
    def hashes(name):
        return {path: digest for digest, path in (s.split() for s in Path(name).read_text().splitlines())}

    sampled, staged = hashes("selected.sha256"), hashes("views.sha256")
    for m in SIDES:
        levels = {row["level"]: row for row in read(m+".json")}
        for level in (12, 13):
            # lagRamses floors rho_b / mean(rho_b) at 0.1 during initialization.
            require(levels[level]["min_delta"] > -.9, "input density floor may change gas mass")
            require(sampled[f"{m}/ics/level_{level:03d}/ic_deltab"] == staged[f"{m}/ic{level}/ic_deltab"],
                    "initial density differs from the simulated input")


def initial_mean(data, model, level):
    row = data[f"level_{level}"]
    require(data["target"] == "g451" and data["mode"] == "models" and data["z"] == 99
            and data["weighting"] == "equal volume within the traced parent cells"
            and data["left"] == "LCDM baryons" and data["right"] == "QUMOND baryons"
            and row["cells"] == COUNT * 8**(level-8), "wrong initial sample")
    delta, = row["density_contrast"]["mean_"+SIDES[model]]
    return 1. + delta


def growth(start, end):
    # Each density is in units of the homogeneous baryon density at its own epoch.
    # The physical volume grows as a^3, cancelling the dilution of the mean density.
    require(all(math.isfinite(x) and x > 0 for x in (start, end)), "invalid gas density")
    f = end / start - 1.
    return dict(initial_density_over_mean=start, final_density_over_mean=end, fractional_change=f,
                trend="gain" if f > 0 else "loss" if f < 0 else "unchanged")


def check_epoch(state):
    require(math.isclose(state["aexp"], EPOCH, rel_tol=1e-11)
            and state["active_stars"] == state["births"] == 0, "wrong epoch or stellar mass exchange")


def original(seed, history):
    result = {}
    for m in SIDES:
        state = history["epoch"]["models"][m]
        check_epoch(state)
        region = state["regions"]["full"]
        row = growth(initial_mean(seed, m, 12), region["density_over_mean"])
        require(region["cells"] == COUNT and math.isclose(
            row["fractional_change"], region["change_since_z99"], rel_tol=0., abs_tol=1.e-12),
                "original gas change not reproduced")
        result[m] = row
    return result


def matched(seed, output):
    require(seed["seed"] == str(SEED) and output["mode"] == "compare"
            and math.isclose(output["aexp"], EPOCH, rel_tol=1.e-11), "wrong seed, epoch or replay")
    result = {"common_l12": {}, "l13": {}}
    for m, ids in WRITERS.items():
        branch = output["models"][m]
        region = branch["region_differences"]["full"]
        require(region["parent_cells"] == COUNT and "ic_deltab" in branch["shared_l12_fields"],
                "incomplete gas coverage")
        expected = [str(BASE/"runs"/f"g451_l{level}_epoch_{m}_{job}"/"output_00001/data_00001.h5")
                    for level, job in zip((12, 13), ids, strict=True)]
        require(branch["snapshots"] == expected, "unexpected writer or reversed resolution")
        for level, label in ((12, "common_l12"), (13, "l13")):
            check_epoch(branch[f"l{level}"])
            result[label][m] = growth(initial_mean(seed, m, level),
                                      region[f"l{level}_density_over_box_mean"])
    return result


def compare(reference, runs):
    rows = dict(original_l12=reference, **runs)
    values = {name: {m: pair[m]["fractional_change"] for m in SIDES} for name, pair in rows.items()}
    for pair in values.values():
        pair["q_minus_l"] = pair["q"] - pair["l"]

    def difference(a, b):
        return {key: values[a][key] - values[b][key] for key in values[a]}

    def pattern(row):
        return row["l"] > 0 > row["q"]

    return dict(aexp=EPOCH, redshift=1/EPOCH-1, parent_cells=COUNT, models=rows,
                q_minus_l={key: value["q_minus_l"] for key, value in values.items()},
                change_at_fixed_level=difference("common_l12", "original_l12"),
                change_with_added_level=difference("l13", "common_l12"),
                lcdm_gain_qumond_loss={key: pattern(row) for key, row in values.items()},
                lcdm_gain_qumond_loss_both_resolutions=all(pattern(values[k]) for k in runs),
                scope="Net gas change relative to each z=99 input in one fixed comoving region. "
                      "The model comparison includes differences in perturbations and expansion.")


if __name__ == "__main__":
    verify_fields()
    ic = read("report.json")
    check_registration(Path("points.txt"), Path("parent_cells.csv.gz"), ic["shift_xyz"])
    old = original(read("original.json"), read("region_history.json"))
    result = compare(old, matched(ic, read("comparison.json")))
    print(json.dumps(result, indent=2, allow_nan=False))
