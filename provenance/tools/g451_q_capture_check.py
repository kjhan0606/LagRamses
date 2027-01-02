"""Check an endpoint capture and the next QUMOND restart in the two-body fixture."""

import json
import re
from pathlib import Path

import h5py
import numpy as np

from check_qumond_cosmo_step import records
from g451_cooling_reuse_compare import compare_native_snapshots
from validate_smbh_capture_ledger import validate_ledger


def check_remnant(native, event, survivor):
    sinks = native["sinks"]
    members = event.members
    masses = np.asarray([m["mass_code"] for m in members])
    positions = np.asarray([m["position_code"] for m in members])
    velocities = np.asarray([m["velocity_code"] for m in members])
    box = native["header"].attrs["boxlen"].item()
    offsets = (positions - positions[0] + box/2) % box - box/2
    centre = (positions[0] + np.average(offsets, axis=0, weights=masses)) % box
    motion = np.average(velocities, axis=0, weights=masses)
    ids = sinks["idsink"][:].tolist()
    if ids.count(survivor) != 1 or any(i <= 2 and i != survivor for i in ids):
        raise ValueError("The checkpoint lost the remnant or reused the retired sink ID")
    if set(ids) - {survivor} != set(range(3, int(sinks.attrs["nindsink"].item()) + 1)):
        raise ValueError("New seeds did not preserve the sink serial counter")
    slot = ids.index(survivor)
    saved_position = np.array([sinks[f"xsink_{i}"][slot] for i in (1, 2, 3)])
    saved_velocity = np.array([sinks[f"vsink_{i}"][slot] for i in (1, 2, 3)])
    np.testing.assert_allclose((saved_position - centre + box/2) % box - box/2, 0., rtol=0., atol=1.e-13)
    np.testing.assert_allclose(saved_velocity, motion, rtol=1.e-12, atol=1.e-15)
    for column, member_key in (("msink", "mass_code"), ("dMsmbh", "accreted_mass_code"),
                               ("Esave", "saved_feedback_energy_code"), ("dMBH_coarse", "bondi_mass_code"),
                               ("dMEd_coarse", "eddington_mass_code")):
        np.testing.assert_allclose(sinks[column][slot], sum(m[member_key] for m in members), rtol=1.e-12, atol=0.)


CAPTURE = "RAR_QUMOND_CAPTURE_V1"
SOURCE = "RAR_NATIVE_SINK_SOURCE_V1"
FEEDBACK = "RAR_NATIVE_SINK_INVENTORY_V1after_feedback"


def check_seed_input(parent):
    """Require a synchronized, self-describing live checkpoint before submitting."""
    h = parent["header"].attrs
    expected = dict(ncpu=4, nstep_coarse=4, nlevelmax=10, qumond_sync_schema=2,
                    qumond_previous_step=3, qumond_source_generation=4, qumond_source_mode=127,
                    qumond_force_enabled=1, qumond_birth_level=5, qumond_initial_particle_level=5,
                    qumond_cloud_schema=1, qumond_cloud_kernel=1, qumond_cloud_units=1,
                    qumond_cloud_boxlen=1., qumond_particle_cloud_width=0.03125, qumond_sink_cloud_width=0.03125)
    for key, value in expected.items():
        if key not in h or h[key].item() != value:
            raise ValueError(f"Invalid seeded restart attribute {key}")
    np.testing.assert_allclose(h["aexp"].item(), .02012, rtol=1.e-12, atol=0.)
    particles = parent["particles"]
    tags = particles["ptypep"][:]
    stars = particles["identity"][:][tags == 1]
    if (len(stars) != 33 or len(set(stars)) != 33 or np.any(stars <= 0)
            or particles.attrs["nstar_tot"].item() != 33 or np.count_nonzero(tags == 2) != 4218
            or len(tags) != 4251 or parent["sinks/idsink"][:].tolist() != [1, 2]
            or parent["sinks"].attrs["nindsink"].item() != 2):
        raise ValueError("Unexpected input to the two-tracer promotion")
    return stars


def capture_history(text, final_sinks):
    """Read list-directed records including wrapped lines and adjacent labels."""
    text = re.sub(r"RAR_NATIVE_SINK_INVENTORY_V1[ \t]+after_feedback", FEEDBACK, text)
    sources = records(text, SOURCE, 7)
    if not len(sources) or sources[-1, 2] != final_sinks:
        raise ValueError("Unexpected final QUMOND source catalogue")
    events = records(text, CAPTURE, 5)
    if len(events) == 1:
        step, time, incoming, remaining, loss = events[0]
        if step != int(step) or (incoming, remaining) != (2, 1) or loss <= 0.:
            raise ValueError("Invalid two-body capture")
        prior, following = text.split(CAPTURE)
        feedback = records(prior, FEEDBACK, 13)
        refreshed = records(following, SOURCE, 7)
        if (not len(feedback) or not np.array_equal(feedback[-1, :3], (step, time, incoming))
                or not len(refreshed) or not np.array_equal(refreshed[0, :3], (step, time, final_sinks))):
            raise ValueError("Expected feedback before capture and a refreshed remnant force afterwards")
    return events


def read_arm(arm, should_capture, final_sinks, *, survivor=2, checkpoint=None):
    events = capture_history((arm / "rank_0.log").read_text(), final_sinks)
    ledger = arm / "smbh_capture_ledger_v1.jsonl"
    blocks = []
    if ledger.exists():
        report = validate_ledger(ledger, captures=blocks)
        if not report.valid or report.duplicate_events:
            raise ValueError(f"Invalid or repeated capture ledger in {arm}")
    if len(events) != int(should_capture) or len(blocks) != len(events):
        raise ValueError(f"Unexpected number of QUMOND captures in {arm}")
    if not should_capture:
        return

    step, _, _, _, loss = events[0]
    event = blocks[0]
    if survivor is None:
        primary = max(event.members, key=lambda m: (m["mass_code"], -m["member_index"]))
        survivor = primary["sink_id"]
    if (event.begin["nstep_coarse"] != int(step)
            or {m["sink_id"] for m in event.members} != {1, 2} or event.begin["primary_sink_id"] != survivor):
        raise ValueError(f"Unexpected capture or survivor in {arm}")
    if checkpoint is not None:
        check_remnant(checkpoint, event, survivor)
    return dict(step=int(step), survivor=survivor, relative_kinetic_loss_code=float(loss))


def output(arm, number):
    label = f"{number:05}"
    directory = arm / f"output_{label}"
    if (directory / "COMPLETE").read_text().strip() != label:
        raise ValueError(f"Incomplete checkpoint in {directory}")
    return directory / f"data_{label}.h5"


def check_seeded(arm):
    logs = (arm / "rank_0.log").read_text()
    flag_changes = records(logs, "RAR_QUMOND_CAPTURE_RESTART_V1", 3)
    if not np.array_equal(flag_changes, [[4, 127, 255]]):
        raise ValueError("A guarded two-tracer QUMOND checkpoint must promote only the capture policy")
    with h5py.File(output(arm, 1), "r") as parent:
        parent_stars = check_seed_input(parent)
    with h5py.File(output(arm, 2), "r") as native:
        hdr = native["header"].attrs
        if any(hdr[key].item() != value for key, value in (("nstep_coarse", 5), ("qumond_source_mode", 255),
                                                           ("qumond_source_generation", 5),
                                                           ("qumond_particle_cloud_width", .03125),
                                                           ("qumond_sink_cloud_width", .03125))):
            raise ValueError("The seeded restart must store a synchronized step-5 checkpoint")
        final_sinks = int(native["sinks"].attrs["nsink"].item())
        stars = int(native["particles"].attrs["nstar_tot"].item())
        saved = native["particles/identity"][:][native["particles/ptypep"][:] == 1]
        if (final_sinks not in (1, 2) or len(saved) != stars or len(set(saved)) != stars
                or not np.isin(parent_stars, saved).all()):
            raise ValueError("The capture must preserve the existing stars and allow at most one new seed")
        event = read_arm(arm, True, final_sinks, survivor=None, checkpoint=native)
        if event["step"] != 4:
            raise ValueError("Expected the single capture in the first restarted step")
    return dict(**event, final_sinks=final_sinks, stars=stars)


def check(root, *, comparator=compare_native_snapshots):
    continuous = root / "continuous"
    restarted = root / "resume"
    captures = dict(serial=read_arm(root / "serial", True, 1), mpi=read_arm(continuous, True, 1))
    read_arm(root / "separated", False, 2)
    read_arm(restarted, False, 1)
    if captures["serial"]["step"] != captures["mpi"]["step"]:
        raise ValueError("The capture must occur at the same step on one and four ranks")
    if (restarted / "rank_0.log").read_text().count("RAR_QUMOND_RESTART_CLOCK_V1") != 1:
        raise ValueError("Missing verified QUMOND restart clock")
    checkpoint = output(continuous, 1)
    with h5py.File(checkpoint, "r") as native:
        header = native["header"].attrs
        if (int(header["nstep_coarse"].item()) != 2 or int(header["qumond_source_generation"].item()) != 2
                or int(header["qumond_source_mode"].item()) != 139
                or int(native["sinks"].attrs["nindsink"].item()) != 2 or native["sinks/idsink"][:].tolist() != [2]):
            raise ValueError("The first checkpoint must store the completed capture and refreshed field")
    final = (output(continuous, 2), output(restarted, 2))
    comparison = comparator(final, relative_roundoff=1.e-6)
    if comparison["step"] != 4 or comparison["sinks"] != 1:
        raise ValueError("The uninterrupted and resumed runs must reach the same one-sink endpoint")
    return dict(capture=captures, restarted=comparison, seeded_promotion=check_seeded(root / "seeded/run"))


if __name__ == "__main__":
    print(json.dumps(check(Path.cwd()), indent=2, allow_nan=False))
