"""Measure the validated high-resolution G451 pair at the common z=49 epoch."""
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import sys

from g451_ic_resolution import registration
from g451_rar_epoch import paired_epoch
from g451_region_history import measure as region_measure
from g451_resolution import initial_cdm_ledger, measure, stellar_associations


STAGE = "l13-z49"
EPOCH = 0.020007157295233967


def write(name, result):
    with Path(name).open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


def analyse(paths, origin, capacity):
    if capacity["target"] != "g451" or capacity["initial_ic_levels"] != [8, 13]:
        raise ValueError("Expected the verified G451 L13 initial conditions")
    hierarchy = capacity["initial_lcdm_hierarchy"]
    if hierarchy["finest"] != 13:
        raise ValueError("Inconsistent G451 L13 particle hierarchy")
    ledger = initial_cdm_ledger(origin, hierarchy)
    ledger["source_checkpoint"] = str(origin)
    write("particles.json", ledger)

    ids, masks, lookup = registration("parent_cells.csv.gz")
    models = {}
    with ThreadPoolExecutor(max_workers=2) as pool:
        scans = {m: pool.submit(region_measure, path, m, ids, masks, lookup)
                 for m, path in paths.items()}
        for model, path in paths.items():
            mass, tracer, row = scans[model].result()
            if not math.isclose(row["aexp"], EPOCH, rel_tol=1e-11):
                raise ValueError("Unexpected L13 comparison epoch")
            summary = json.loads((path.parents[1] / "summary.json").read_text())
            row["sinks"] = summary["sinks"]
            row["region_masses"] = {
                name: dict(cells=int(mask.sum()), density_over_box_mean=float(mass[mask].mean()),
                           tracer_mass_fraction=float(tracer[mask].sum() / mass[mask].sum()))
                for name, mask in masks.items()
            }
            models[model] = row

    report = dict(stage=STAGE, z=1/EPOCH-1, scope="pair", models=models)
    write("report.json", report)
    rar = paired_epoch(paths, report)
    write("stellar_rar.json", rar)
    associations = stellar_associations(rar, report)
    with ThreadPoolExecutor(max_workers=2) as pool:
        census = {m: pool.submit(measure, path, m, report, ledger, association=associations.get(m))
                  for m, path in paths.items()}
        models = {m: result.result() for m, result in census.items()}
    write("resolution.json", dict(stage=STAGE, z=report["z"], models=models,
                                 verified_rar_report=True))


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Run without Python optimization")
    left, right, origin, capacity = map(Path, sys.argv[1:])
    analyse({"l": left, "q": right}, origin, json.loads(capacity.read_text()))
