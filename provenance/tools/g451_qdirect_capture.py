"""Check continuity across a change of the production binary in a small QUMOND box."""
import json
from pathlib import Path

import h5py
import numpy as np

from check_qumond_cosmo_step import records
from g451_capture_audit import compare, grids
from g451_capture_restart import header
from g451_live_header import counts
from g451_q_capture_check import check_seed_input, check_seeded, output, read_arm
from g451_qbh_pair import ledger
from g451_repack import stored_values


def unchanged(raw, promoted):
    allowed = {"header/ngrid_current"}
    if promoted:
        allowed.add("header/qumond_source_mode")
    if raw["changed_attributes"].keys() - allowed or raw["changed_datasets"]:
        raise ValueError("The replacement changed the stored solution")


def identities(f):
    tags = f["particles/ptypep"][:]
    ids = stored_values(f["particles/identity"])
    stars = ids[tags == 1]
    if len(stars) != len(set(stars)) or (stars <= 0).any():
        raise ValueError("Invalid stellar IDs")
    return ids, set(map(int, stars))


def group_checks(log, arm):
    groups = records(log, "RAR_QUMOND_CAPTURE_GROUPS_V1", 3)
    expected = {"original": [], "guarded": [], "promoted": [[i, 2, 2] for i in range(4, 8)],
                "forced": [[4, 2, 1]]}
    np.testing.assert_array_equal(groups, np.array(expected[arm]).reshape(-1, 3))
    return groups.astype(int).tolist()


def inspect(folder, inherited):
    promoted = folder.name == "promoted"
    read_arm(folder, False, 2)
    log = (folder / "rank_0.log").read_text()
    groups = group_checks(log, folder.name)
    changes = records(log, "RAR_QUMOND_CAPTURE_RESTART_V1", 3)
    expected = [[4, 127, 255]] if promoted else np.empty((0, 3))
    np.testing.assert_array_equal(changes, expected)
    census = counts(folder / "output_00002")
    if not census["match"] or census["hdf5"] != dict(total=4283, dm=0, stars=65, sinks=2, clouds=4218):
        raise ValueError(f"Wrong particle counts in {folder}: {census}")
    history, births = ledger(folder, 4)
    with h5py.File(output(folder, 2)) as f:
        mesh = grids(f) if folder.name == "original" else header(f)
        h = f["header"].attrs
        mode = 255 if promoted else 127
        for key, value in dict(ncpu=4, nstep_coarse=8, qumond_sync_schema=2, qumond_previous_step=7,
                               qumond_source_generation=8, qumond_source_mode=mode,
                               qumond_particle_cloud_width=.03125, qumond_sink_cloud_width=.03125).items():
            if h[key].item() != value:
                raise ValueError(f"{folder} failed {key}")
        ids, stars = identities(f)
        if inherited & births.keys() or inherited | births.keys() != stars:
            raise ValueError("Unexpected stellar birth history")
        np.testing.assert_array_equal(f["sinks/idsink"][:], [1, 2])
        np.testing.assert_array_equal(np.unique(ids[f["particles/ptypep"][:] == 2], return_counts=True),
                                      ([-2, -1], [2109, 2109]))
        return dict(groups=groups, mode=mode, aexp=h["aexp"].item(), mesh=mesh, census=census, births=births, history=history)


def verify():
    arms = list(map(Path, ("original", "guarded", "promoted")))
    with h5py.File(output(arms[0], 1)) as f:
        check_seed_input(f)
        _, inherited = identities(f)
    result = {}
    for arm in arms:
        result[arm.name] = inspect(arm, inherited)
    for arm in arms[1:]:
        with h5py.File(output(arms[0], 2)) as a, h5py.File(output(arm, 2)) as b:
            raw = compare(a, b)
            Path(arm.name + "-comparison.json").write_text(json.dumps(raw, indent=2, allow_nan=False)+"\n")
            np.testing.assert_array_equal(identities(a)[0], identities(b)[0])
        unchanged(raw, arm.name == "promoted")
        for key in ("history", "births", "census", "aexp"):
            if result[arm.name][key] != result["original"][key]:
                raise ValueError(f"Different {key} in {arm}")
        result[arm.name]["comparison"] = raw
    forced = Path("forced")
    groups = group_checks((forced / "rank_0.log").read_text(), "forced")
    event = check_seeded(forced)
    with h5py.File(output(forced, 2)) as f:
        _, stars = identities(f)
        if not inherited <= stars or event["final_sinks"] != 1 or event["stars"] != 41 or event["survivor"] != 1:
            raise ValueError("Forced capture changed the expected remnant or stellar census")
        result["forced"] = dict(event=event, groups=groups, mesh=header(f), aexp=f["header"].attrs["aexp"].item())
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required by the mass and feedback checks")
    print(json.dumps(verify(), indent=2, allow_nan=False))
