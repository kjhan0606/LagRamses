"""Compare the original G451 z=29 continuation with a capture-enabled restart."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from check_qumond_cosmo_step import records
from g451_q29_remap import PARENT, check_parent, deck
from g451_rank_epoch import replace, verify_output
from g451_regrid import compare_samples
from g451_writer import check as writer
from g451_z39_fft_replay import history

ARMS = ("original", "promote", "resume")
START = 959
LEAVES = 49116852
CHILD = Path("promote/output_00007/data_00007.h5")


def settings(text):
    base = deck(text, START + 2)
    save = replace(replace(base, "nstepmax", START + 2, START + 1), "foutput", 10**9, START + 1)
    return dict(original=base, promote=save, resume=replace(base, "nrestart", 6, 7))


def inputs(stage):
    state = json.loads((PARENT/"summary.json").read_text())
    if not check_parent(state) or state["step"] != START or state["leaves"] != LEAVES:
        raise ValueError("Expected the verified gas state at step 959")
    for arm, text in settings((PARENT/"effective.nml").read_text()).items():
        path = Path(arm)/"effective.nml"
        if stage:
            path.parent.mkdir()
            path.write_text(text)
        elif path.read_text() != text:
            raise ValueError("Unexpected namelist change")
    if not stage and verify_output(PARENT, "q") != PARENT/"output_00006/data_00006.h5":
        raise ValueError("Wrong input checkpoint")


def checkpoint():
    if (CHILD.parent/"COMPLETE").read_text().strip() != "00007" or CHILD.resolve() != Path.cwd()/CHILD:
        raise ValueError("Incomplete or linked test output")
    with h5py.File(CHILD, "r") as f:
        source = writer(f, "q", 64)
        h = f["header"].attrs
        expected = dict(qumond_source_mode=255, qumond_sync_schema=2, qumond_previous_step=START,
                        nstep_coarse=START+1, qumond_source_generation=START+1, qumond_birth_level=20,
                        qumond_force_enabled=1, levelmin=8, nlevelmax=20,
                        qumond_particle_cloud_width=2.**-19, qumond_sink_cloud_width=2.**-19)
        for key, value in expected.items():
            if h[key].item() != value:
                raise ValueError("Wrong checkpoint attribute "+key)
        owned = sum(int(m["ngrid_per_cpu"][0]) for m in f["amr"].values())
        a = float(h["aexp"].item())
        if (owned <= 0 or owned != h["ngrid_current"].item() or not 1/30 < a < .04
                or f["particles"].attrs["npart_total"].item() or f["sinks"].attrs["nsink"].item()):
            raise ValueError("Unexpected mesh, epoch or population")
        return dict(first_rank_own_oct_count=owned, aexp=a, mode=255, source=source,
                    proper_time=h["qumond_proper_time"].item(), bytes=CHILD.stat().st_size)


def switch(log, arm):
    row = records(log, "RAR_QUMOND_CAPTURE_RESTART_V1", 3)
    expected = [[START, 127, 255]] if arm == "promote" else np.empty((0, 3))
    np.testing.assert_array_equal(row, expected)
    if "RAR_QUMOND_CAPTURE_V1" in log:
        raise ValueError("Capture reported in gas-only state")


def read(arm, leaves):
    path = Path(arm)
    log = (path/"rank_0.log").read_text()
    switch(log, arm)
    start = START + int(arm == "resume")
    steps, mesh, fields, gas, timing = history(log, 2 if arm == "original" else 1,
                                               start=start, leaves=leaves)
    clock = records(log, "RAR_QUMOND_RESTART_CLOCK_V1", 3)
    assert clock.shape == (1, 3) and clock[0, 0] == start
    np.testing.assert_allclose(clock[0, 1], steps[0, 1], rtol=0, atol=1.e-11)
    data = []
    for rank in range(64):
        rows = records((path/f"rank_{rank}.log").read_text(), "RAR_QUMOND_GUESS_SAMPLE_V1", 13)
        if (not len(rows) or len(rows) > 256*len(fields) or np.any(rows[:, 7] <= 0)
                or np.any((rows[:, 4:7] < 0) | (rows[:, 4:7] >= 1))):
            raise ValueError(f"Invalid field sample at rank {rank}")
        data.append(rows)
    summary = dict(steps=steps.tolist(), regrids=mesh.tolist(), publications=fields.tolist(),
                   inventory=gas.tolist(), seconds=timing.tolist(), clock=clock[0].tolist())
    return summary, np.concatenate(data)


def metrics(a, b, target):
    if not len(a) or a.shape != b.shape:
        raise ValueError("Mismatched sample counts")
    np.testing.assert_array_equal(a[:, :7], b[:, :7])
    selected = target[tuple(np.floor(a[:, 4:7]*256).astype(int).T)]
    results = dict(box=compare_samples(a, b), zoom=compare_samples(a[selected], b[selected]))
    for row in results.values():
        for key in ("max_force_difference_over_rms", "relative_rms_density"):
            if not 0 <= row[key] <= 1.e-7:
                raise ValueError("Field mismatch "+str(row))
    return results


def compare():
    runtime = {}
    for arm in ARMS:
        runtime[arm] = dict(row.split("=", 1) for row in (Path(arm)/"runtime.txt").read_text().splitlines()
                            if row.startswith("RAR_"))
    key = "RAR_QUMOND_POST_FEEDBACK_CAPTURE"
    if (key in runtime["original"] or runtime["promote"] != {**runtime["original"], key:"1"}
            or runtime["promote"] != runtime["resume"]):
        raise ValueError("Uncontrolled QUMOND switches")
    saved = checkpoint()
    old, a = read("original", LEAVES)
    new, b = read("promote", LEAVES)
    final, c = read("resume", new["publications"][-1][2])
    np.testing.assert_allclose(saved["proper_time"], final["clock"][2], rtol=1.e-12, atol=1.e-13)
    np.testing.assert_allclose(saved["aexp"], new["inventory"][-1][1], rtol=1.e-12)
    np.testing.assert_array_equal(old["clock"], new["clock"])
    np.testing.assert_array_equal(old["regrids"], new["regrids"]+final["regrids"])
    old_gas = np.array(old["inventory"])
    gas = np.array(new["inventory"]+final["inventory"])
    np.testing.assert_array_equal(old_gas[:, [0, 1, 2, 22]], gas[:, [0, 1, 2, 22]])
    np.testing.assert_allclose(old_gas[:, [3, 7, 21]], gas[:, [3, 7, 21]], rtol=1.e-7, atol=0)
    np.testing.assert_allclose(old["steps"], new["steps"]+final["steps"], rtol=1.e-12, atol=0)
    # The resumed run publishes one additional field at the instant it reads the file.
    if not 1/30 < saved["aexp"] < gas[1, 1] < .04:
        raise ValueError("Wrong scale factor sequence")
    baseline = np.array(old["publications"])
    stitched = np.array(new["publications"]+final["publications"][1:])
    np.testing.assert_array_equal(baseline[:, :3], stitched[:, :3])
    np.testing.assert_allclose(baseline[:, 9], stitched[:, 9], rtol=1.e-7, atol=0)
    np.testing.assert_allclose(final["publications"][0][9], new["publications"][-1][9], rtol=1.e-7, atol=0)
    cells = np.genfromtxt("parent_cells.csv.gz", names=True, delimiter=",")
    target = np.zeros((256,)*3, dtype=bool)
    target[tuple(cells[k].astype(int) for k in ("ix","iy","iz"))] = True
    assert target.sum() == 2015
    # The initial field in the second invocation has step 960 at the saved time.
    # The continuous run has no publication at that step until the next kick.
    comparisons = []
    for step, trial, report in ((START, b, new), (START+1, c, final)):
        by_step = a[a[:, 0] == step]
        end = report["steps"][0][2]
        if step != START:
            trial = trial[np.isclose(trial[:, 2], end, rtol=0, atol=1.e-11)]
        for epoch, _, instant in np.unique(by_step[:, :3], axis=0):
            assert epoch == step and np.any(np.isclose([report["steps"][0][1], end], instant, rtol=0, atol=1.e-11))
        np.testing.assert_array_equal(by_step[:, :7], trial[:, :7])
        for key in np.unique(by_step[:, :3], axis=0):
            select = np.all(by_step[:, :3] == key, axis=1)
            comparisons.append(dict(epoch=key.tolist(), **metrics(by_step[select], trial[select], target)))
        if not np.any((by_step[:, 1] == step+1) & np.isclose(by_step[:, 2], end, rtol=0, atol=1.e-11)):
            raise ValueError("No final gravity sample")
    return dict(checkpoint=saved, fields=comparisons, original=old, promoted=new, resumed=final,
                peak_inventory_fractional_change=float(abs(gas[:, [3,7,21]]/old_gas[:, [3,7,21]]-1).max()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    if sys.argv[1] in ("stage", "check"):
        inputs(sys.argv[1] == "stage")
    else:
        print(json.dumps({"checkpoint": checkpoint, "compare": compare}[sys.argv[1]](), indent=2, allow_nan=False))
