"""Measure the validated high-resolution G451 pair at a common expansion factor."""
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import sys

from g451_ic_resolution import registration
from g451_l13_history import EPOCHS as CHECKPOINT_EPOCHS, LATE_EPOCHS
from g451_rar_epoch import L13_RADII_KPC, paired_epoch
from g451_region_history import measure as region_measure
from g451_resolution import initial_cdm_ledger, measure, sampling_radii, stellar_associations
from g451_rotation_extent import common_tagged_intervals, measure_branch, stellar_frame_readiness


STAGE = "l13-z49"
EPOCH = CHECKPOINT_EPOCHS["z49"]
EPOCHS = {STAGE: EPOCH, **{f"l13-z{z}": CHECKPOINT_EPOCHS[f"z{z}"] for z in LATE_EPOCHS}}


def write(name, result):
    with Path(name).open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


def analyse(paths, origin, capacity, *, stage=STAGE):
    epoch = EPOCHS[stage]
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
        scans = {m: pool.submit(region_measure, path, m, ids, masks, lookup, coverage_ic_level=hierarchy["finest"])
                 for m, path in paths.items()}
        for model, path in paths.items():
            mass, tracer, row = scans[model].result()
            if not math.isclose(row["aexp"], epoch, rel_tol=1e-11):
                raise ValueError("Unexpected L13 comparison epoch")
            summary = json.loads((path.parents[1] / "summary.json").read_text())
            row["sinks"] = summary["sinks"]
            row["region_masses"] = {
                name: dict(cells=int(mask.sum()), density_over_box_mean=float(mass[mask].mean()),
                           tracer_mass_fraction=float(tracer[mask].sum() / mass[mask].sum()))
                for name, mask in masks.items()
            }
            models[model] = row

    report = dict(stage=stage, z=1 / epoch - 1, scope="pair", models=models)
    write("report.json", report)
    rar = paired_epoch(paths, report, radii=L13_RADII_KPC)
    write("stellar_rar.json", rar)
    associations = stellar_associations(rar, report)
    radii = sampling_radii(rar)
    with ThreadPoolExecutor(max_workers=2) as pool:
        census = {m: pool.submit(measure, path, m, report, ledger, association=associations.get(m),
                                 sample_radii=radii)
                  for m, path in paths.items()}
        models = {m: result.result() for m, result in census.items()}
    resolution = dict(stage=stage, z=report["z"], models=models, verified_rar_report=True)
    write("resolution.json", resolution)
    review = stellar_frame_readiness(rar, resolution)
    if epoch == 1 and review["decision"] == "continue_hydro":
        review["decision"] = "present_epoch_without_comparable_rotation"
    write("rotation_review.json", review)
    with ThreadPoolExecutor(max_workers=2) as pool:
        gas = {m: pool.submit(measure_branch, path, m, report["models"],
                              hubble_kms_per_kpc=rar["models"][m]["hubble_kms_per_kpc"])
               for m, path in paths.items()}
        profiles = {m: result.result() for m, result in gas.items()}
    write("gas_streaming.json", dict(stage=stage, z=report["z"], models=profiles,
                                    common_tagged_streaming_samples_proper_kpc=common_tagged_intervals(profiles)))


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Run without Python optimization")
    if len(sys.argv) not in (5, 6):
        raise ValueError("Expected a checkpoint pair, the original CDM checkpoint and the IC inventory")
    left, right, origin, capacity = map(Path, sys.argv[1:5])
    stage = sys.argv[5] if len(sys.argv) == 6 else STAGE
    analyse({"l": left, "q": right}, origin, json.loads(capacity.read_text()), stage=stage)
