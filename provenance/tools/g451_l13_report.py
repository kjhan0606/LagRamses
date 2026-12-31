"""Compare the stellar census, gas streaming and measured clocks of a G451 pair."""
from concurrent.futures import ProcessPoolExecutor
from itertools import pairwise
import json
import math
from pathlib import Path
import sys

import numpy as np

from g451_budget import measured_series, project
from g451_centre_rings import RADII, UnresolvedSpin, centred_profiles
from g451_rar_epoch import particle_counts
from g451_region_history import measure, registration
from g451_resources import read_accounting
from g451_rotation_extent import streaming_intervals

A_FIRST = 0.011699877790578905
A_Z49 = 0.020007157295233967
TARGETS = {"z49_reference": A_Z49, "z39": 1 / 40}
RANKS = {"replay": {"l": 8, "q": 16}, "first": {"l": 32, "q": 64}}
STELLAR_RADIUS_KPC = 2.


def read(path):
    return json.loads(path.read_text())


def gas_region(path, model):
    ids, cells, masks, _ = registration()
    lookup = np.full((256,) * 3, -1, dtype=np.int32)
    lookup[tuple(cells.T)] = np.arange(len(ids))
    return measure(path, model, ids, masks, lookup)[2]


def checkpoint_report(path, model, stage, states, summary, bill):
    state = states[model]
    run = path.parents[1]
    clock = measured_series(run, model, 1, bill, summary, RANKS[stage][model], 0, .01)
    hours = {name: project([clock], model, scale, step_limit=1024) for name, scale in TARGETS.items()}
    centre = state["peaks"]["tag"]["xyz_box"]
    local_stars = 0
    if summary["active_stars"]:
        local = particle_counts(path, centre, state["box_kpc"], STELLAR_RADIUS_KPC)
        local_stars = local["positive_mass_stars"]
        if local_stars > summary["active_stars"]:
            raise ValueError("Local stellar count exceeds the certified total")
    try:
        profiles = centred_profiles(path, model, states)
    except UnresolvedSpin as error:
        streaming = dict(status="unresolved_spin", reason=str(error), intervals={})
    else:
        intervals = {name: streaming_intervals(row["rings"]) for name, row in profiles["profiles"].items()}
        streaming = dict(status="measured", intervals=intervals, **profiles)
    return dict(checkpoint=str(path), region=state, sinks=summary["sinks"],
                stellar_aperture=dict(centre_box=centre, radius_proper_kpc=STELLAR_RADIUS_KPC,
                                      positive_mass_stars=local_stars),
                gas_streaming=streaming, measured_clock=clock[0], forecast=hours)


def common_tagged_intervals(models):
    # The axes are estimated independently. Test agreement in radial support
    # without requiring their azimuthal signs to agree across models.
    covered = []
    for branch in models.values():
        gas = branch["gas_streaming"]
        if gas["status"] != "measured":
            return None
        tag = gas["intervals"][gas["selections"]["tag"]]
        covered.append({pair for span in tag["intervals"]
                        for pair in pairwise(span["sampled_radii_proper_kpc"])})
    return sorted(covered[0] & covered[1])


def main(stage, left, right, left_job, right_job):
    paths = {"l": Path(left), "q": Path(right)}
    jobs = {"l": left_job, "q": right_job}
    if jobs["l"] == jobs["q"]:
        raise ValueError("Expected two distinct G451 writers")
    bills = read_accounting("accounting.psv")
    summaries = {m: read(path.parents[1] / "summary.json") for m, path in paths.items()}
    for m, path in paths.items():
        a = summaries[m]["aexp"]
        if (not math.isclose(a, A_FIRST, rel_tol=1e-11) or summaries[m]["model"] != m
                or path.stem != "data_00001" or path.is_symlink()):
            raise ValueError("Mixed G451 checkpoints or epochs")
    with ProcessPoolExecutor(max_workers=2) as pool:
        tasks = {m: pool.submit(gas_region, path, m) for m, path in paths.items()}
        states = {m: task.result() for m, task in tasks.items()}
        tasks = {m: pool.submit(checkpoint_report, path, m, stage, states, summaries[m], bills[jobs[m]])
                 for m, path in paths.items()}
        models = {m: task.result() for m, task in tasks.items()}
    common = common_tagged_intervals(models)
    print(json.dumps(dict(stage=stage, aexp=A_FIRST, redshift=1 / A_FIRST - 1, radial_samples_proper_kpc=RADII,
                          models=models, common_tagged_streaming_samples_proper_kpc=common),
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
