"""Prepare the first fixed-epoch output of the G451 common-input L12 control."""
import json
import math
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_l13_continue import L12, estimate, first_step_a, mpi_accounting
from g451_resources import read_accounting
from zoom_epoch import measure, prepare as prepare_epoch


def load(path):
    return json.loads(Path(path).read_text())


def prepare(model, prior, reference, old_step, rank_gib, hours):
    first_id, epoch_id, ranks = L12[model]
    gate_id = prior.name.rsplit("_", 1)[-1]
    archived = load(reference / "summary.json")
    left, right = (load(f"archive_{branch}.json") for branch in "lq")
    if (left["model"], right["model"]) != ("l", "q") or not math.isclose(
        left["aexp"], right["aexp"], rel_tol=1e-12, abs_tol=0
    ):
        raise ValueError("The reference redshifts differ")
    if archived != (left if model == "l" else right):
        raise ValueError("Incorrect L12 reference")
    initial = load(prior / "reader.json")
    if initial["model"] != model or initial["initial_max_level"] != 12:
        raise ValueError("The matched L12 reader check is required")

    table = read_accounting("accounting.psv")
    first = mpi_accounting(table, first_id, ranks)
    gate = mpi_accounting(table, gate_id, ranks)
    old_epoch = mpi_accounting(table, epoch_id, ranks)
    forecast = estimate(first_step_a(old_step / "rank_0.log", model),
                        first_step_a(prior / "rank_0.log", model), first, gate,
                        right["aexp"], archived["step"], old_epoch["elapsed_s"])
    # Keep the original full-run cost in the budget even if startup is faster.
    required_hours = max(forecast["requested_hours"], math.ceil(1.5 * old_epoch["elapsed_s"] / 3600))
    if required_hours > hours or 1.25 * forecast["estimated_steps"] > 1024:
        raise ValueError("The measured L12 interval needs a larger time allocation")
    if 1.25 * max(gate["peak_rank_gib"], old_epoch["peak_rank_gib"]) > rank_gib:
        raise ValueError("The measured L12 peak memory needs a larger allocation")

    source = reference / "output_00001/data_00001.h5"
    if source.is_symlink() or source.stat().st_size != archived["checkpoint_bytes"]:
        raise ValueError("The reference checkpoint size changed")
    Path("initial.json").write_text(json.dumps(dict(inventory_leaves=initial["initial_hydro_leaves"],
                                                   initial_cdm=initial["inventory_cdm_count"])) + "\n")
    policy = prepare_epoch(model, source, None, fixed_aexp=right["aexp"])
    return dict(**policy, reader_gate=gate_id, ranks=ranks, allocated_gib_per_rank=rank_gib,
                allocated_hours=hours, minimum_hours=required_hours, first_step=gate,
                reference_epoch=old_epoch, forecast=forecast, output_number=1)


def verify(model, prior):
    old, new = (load(path) for path in (prior / "reader.json", "reader.json"))
    for key in ("model", "initial_max_level", "initial_octs", "initial_hydro_leaves", "inventory_cdm_count"):
        if new[key] != old[key]:
            raise ValueError("Initial inventory changed for " + key)
    for key in ("inventory_gas_mass_box", "inventory_tagged_gas_mass_box",
                "inventory_cdm_mass_box", "inventory_scale_factor"):
        np.testing.assert_allclose(new[key], old[key], rtol=1.e-9, atol=0, err_msg=key)
    policy = load("policy.json")
    output = Path("output_00001/data_00001.h5")
    with h5py.File(output) as snapshot:
        if snapshot["header"].attrs["ncpu"].item() != policy["ranks"]:
            raise ValueError("Unexpected number of checkpoint ranks")
    return measure(output, model, 20, policy["matched_aexp"], qumond_step=None)


if __name__ == "__main__":
    operation, model, parent, *args = sys.argv[1:]
    if operation == "prepare":
        reference, old, gib, hours = args
        result = prepare(model, Path(parent), Path(reference), Path(old), int(gib), int(hours))
    elif operation == "verify" and not args:
        result = verify(model, Path(parent))
    else:
        raise ValueError("Expected prepare or verify")
    print(json.dumps(result, indent=2, allow_nan=False))
