"""Measure the original G451 QUMOND gas at z=29 before the other writer finishes."""
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
import math
from pathlib import Path
import sys

import h5py
import numpy as np

import g451_birth_conditions as birth
import g451_region_history as region
from g451_centre_rings import RADII, UnresolvedSpin, aperture_moments, profile
from g451_rotation_extent import snapshot_rate, streaming_intervals
from peak_qpp_p3_epoch import particle_inventory

SITES = ("tag", "full", "intersection")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_text())


def reference(report, measured):
    check(report["stage"] == "z39" and report["scope"] == "pair", "expected z39 pair")
    state = report["models"]["q"]
    check(state["step"] == 779 and math.isclose(state["aexp"], .025, rel_tol=1.e-11),
          "unexpected z39 QUMOND checkpoint")
    refs = measured["centre_rings"]["q"]
    h = measured["spheres"]["q"]["H_kms_per_kpc"]
    result = {}
    for site in SITES:
        old = refs["profiles"][refs["selections"][site]]
        check(old["xyz_box"] == state["peaks"][site]["xyz_box"], "wrong reference peak")
        result[site] = motion(old, h)
    return result


def motion(p, h):
    check(math.isfinite(h) and h > 0, "missing expansion rate")
    check([r["r_kpc"] for r in p["rings"]] == RADII, "incomplete ring sequence")
    intervals = streaming_intervals(p["rings"], hubble_kms_per_kpc=h)
    return dict(status="measured", profile=p, proper=intervals, hubble_kms_per_kpc=h)


def compare_sites(old, state, moments, sample, h):
    """Use the instantaneous aperture velocity and spin at each distinct position."""
    frames, changes = {}, {}
    for site in SITES:
        current = tuple(state["peaks"][site]["xyz_box"])
        fixed = tuple(old[site]["profile"]["xyz_box"])
        changes[site] = dict(separation_at_z29_proper_kpc=float(
            region.separation_kpc(current, fixed, state["box_kpc"])))
        for key, centre in (("new_peak", current), ("previous_position", fixed)):
            if centre not in frames:
                try:
                    frames[centre] = motion(sample(centre, moments[centre]), h)
                except UnresolvedSpin as exc:
                    frames[centre] = dict(status="unresolved_spin", reason=str(exc),
                                          xyz_box=centre, local_gas_cells=moments[centre].count)
            changes[site][key] = frames[centre]
    return changes


def census(handle, state):
    hdr = handle["header"].attrs
    check(hdr["qumond_force_enabled"].item() == 1 and
          hdr["qumond_source_generation"].item() == state["step"], "wrong QUMOND field")
    counts = particle_inventory(handle)
    check(all(state[k] == value for k, value in counts.items()), "particle inventory mismatch")
    return counts


def analyse(run):
    check(__debug__, "verification needs assertions")
    s = read(run/"summary.json")
    policy = read(run/"policy.json")
    check(run.name == "g451_z29_q_1913546" and s["model"] == "q"
          and policy["route"] == "qfirst39" and policy["start_step"] == 779
          and 779 < s["step"] <= 1291 and math.isclose(s["aexp"], 1/30, rel_tol=1e-11),
          "unexpected writer, parent or epoch")
    path = run/"output_00006/data_00006.h5"
    check(path.resolve(strict=True) == path and s["checkpoint_bytes"] == path.stat().st_size,
          "incorrect snapshot path or length")
    before = path.stat()
    with h5py.File(path, "r") as handle:
        inventory = census(handle, s)
    old = reference(read(Path("report.json")), read(Path("measurements.json")))
    h = snapshot_rate(path, s)
    ids, cells, masks, _ = region.registration()
    lookup = np.full((256,)*3, -1, dtype=np.int32)
    lookup[tuple(cells.T)] = np.arange(len(ids))
    _, _, state = region.measure(path, "q", ids, masks, lookup)
    state["tagged_leaves_by_level"] = {str(k): n for k, n in state["tagged_leaves_by_level"].items()}
    # Each reader opens its own HDF5 handle. The parent evaluates the rings
    # while one worker tests the mass, temperature, density and level cuts.
    with ProcessPoolExecutor(max_workers=1, mp_context=multiprocessing.get_context("spawn")) as pool:
        pending = pool.submit(birth.measure, path, "q", state)
        centres = {tuple(state["peaks"][k]["xyz_box"]) for k in SITES}
        centres.update(tuple(old[k]["profile"]["xyz_box"]) for k in SITES)
        moments = aperture_moments(path, sorted(centres), state)
        sites = compare_sites(old, state, moments, lambda c, m: profile(path, c, m), h)
        conditions = pending.result()
    after = path.stat()
    check((before.st_ino, before.st_size, before.st_mtime_ns) ==
          (after.st_ino, after.st_size, after.st_mtime_ns), "snapshot changed")
    return dict(scope="original G451 QUMOND only", writer=1913546, model="q",
                reference_z39=old, inventory=inventory, stellar_conditions=conditions,
                state=state, comparison_z29=sites, radial_frame="proper",
                aperture_proper_kpc=2., azimuths=64)


if __name__ == "__main__":
    birth.test()
    print(json.dumps(analyse(Path(sys.argv[1])), indent=2, allow_nan=False))
