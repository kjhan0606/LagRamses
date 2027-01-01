"""Compare fixed-epoch G451 snapshots from the L12 view and the L13 hierarchy."""

from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
import re
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np

from g451_l13_history import EPOCHS, LATE_PREDECESSORS, at_epoch, history
from g451_radial_flow import RADII, quadrature
from g451_region_history import measure, separation_kpc
from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_ring_forces import leaf_forces


LLF_EPOCHS = ("z39", *LATE_PREDECESSORS)


def registration(path):
    table = np.genfromtxt(path, names=True, delimiter=",")
    ids = table["parent_id"].astype(np.int64)
    xyz = np.column_stack([table[k] for k in ("ix", "iy", "iz")]).astype(int)
    masks = {name: table[name] == 1 for name in ("intersection", "union")}
    masks["full"] = np.ones(len(ids), dtype=bool)
    if (not np.all(np.diff(ids) > 0) or not np.all((0 <= xyz) & (xyz < 256))
            or len(np.unique(xyz, axis=0)) != 2015 or len(ids) != 2015
            or masks["intersection"].sum() != 175 or masks["union"].sum() != 223
            or np.any(masks["intersection"] & ~masks["union"])):
        raise ValueError("Invalid G451 parent-cell selection")
    lookup = np.full((256,) * 3, -1, dtype=np.int32)
    lookup[tuple(xyz.T)] = np.arange(len(ids))
    return ids, masks, lookup


def verify_snapshot(run, marker, number=1):
    if (run / "FAILED").exists() or (run / "COMPLETE").read_text().strip() != marker:
        raise ValueError(f"Unverified snapshot in {run}")
    checkpoint = run / f"output_{number:05d}/data_{number:05d}.h5"
    relative = str(checkpoint.relative_to(run))
    if (checkpoint.resolve() != checkpoint.absolute() or not checkpoint.is_file()
            or relative not in entries(run / "checkpoint.sha256")):
        raise ValueError(f"Expected a recorded native checkpoint in {run}")
    manifests = ("artifacts.sha256", "checkpoint.sha256")
    subprocess.run(["sha256sum", "--strict", "--status", "-c", *manifests], cwd=run, check=True)
    return checkpoint, {name: digest(run / name) for name in manifests}


def common_initial_fields(coarse, fine, staged):
    for level in range(8, 12):
        if not (coarse / f"ic{level}").samefile(fine / f"ic{level}"):
            raise ValueError(f"Initial L{level} views differ")
    low, high = coarse / "ic12", fine / "ic12"
    fields = sorted(p.name for p in high.glob("ic_*"))
    if fields != sorted(p.name for p in low.glob("ic_*")) or "ic_refmap" not in fields:
        raise ValueError("Incomplete L12 fields")
    for field in fields:
        shared = (low / field).samefile(high / field)
        if shared != (field != "ic_refmap"):
            raise ValueError(f"Unexpected sharing of L12 {field}")
    if (coarse / "ic13").exists() or not (fine / "ic13").samefile(staged / "ic13"):
        raise ValueError("Unexpected L13 initial level")
    return [field for field in fields if field != "ic_refmap"]


INITIAL_REFINEMENT = "source/patch/cuRamses/init_refine.f90"
INITIAL_OBJECT = "source/bin/init_refine.o"
INITIAL_SOURCE_DIGESTS = (
    "cfca4a46809571d5362df7f2c4173a3813b83d0ce8b1586beb8408531029e41c",
    "a9c9664ca2aac84d347e0a7009894b50a01fa90786ed709f2bef83efc9add319",
)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def entries(path):
    rows = [line.split(maxsplit=1) for line in path.read_text().splitlines()]
    record = {name: value for value, name in rows}
    if len(record) != len(rows) or any(not re.fullmatch(r"[0-9a-f]{64}", value) for value in record.values()):
        raise ValueError(f"Invalid checksum manifest {path}")
    return record


def check_recorded_file(path, expected):
    if digest(path) != expected:
        raise ValueError(f"File differs from the build record: {path}")


def initial_balance_marker(run):
    with (run / "rank_0.log").open() as stream:
        count = 0
        for line in stream:
            if line.strip() == "RAR_GRAFIC_INIT_BALANCE_V1":
                count += 1
            if "RAR_QUMOND_EVOLVE_BEGIN_V1" in line:
                return count
    raise ValueError(f"Missing QUMOND evolution marker in {run}")


def verify_executables(model, coarse, fine):
    """Accept the matched binary or the audited QUMOND initialization relink."""
    relink_binary = "source/bin/ramses_final3d"
    records = [entries(run / "inputs.sha256") for run in (coarse, fine)]
    binaries = [digest(run / "ramses_final3d") for run in (coarse, fine)]
    if binaries != [record.get("ramses_final3d") for record in records]:
        raise ValueError("A resolution run has an unrecorded executable")
    if binaries[0] == binaries[1]:
        return dict(mode="identical", sha256=dict(l12=binaries[0], l13=binaries[1]))
    if model != "q":
        raise ValueError("The two resolutions use different executables")

    builds = fine.parent.parent / "builds"
    candidates = [Path(name) for name in records[1]]
    candidates = [path for path in candidates
                  if path.parent.parent == builds and path.name == "artifacts.sha256"
                  and re.fullmatch(r"g451_l13_initial_q_[1-9][0-9]*", path.parent.name)]
    if len(candidates) != 1:
        raise ValueError("The QUMOND L13 run does not name one verified initialization relink")
    manifest, = candidates
    relink = manifest.parent
    check_recorded_file(manifest, records[1][str(manifest)])
    if (relink / "COMPLETE").read_text().strip() != "G451_L13_Q_INITIAL_BALANCE_BUILD_VERIFIED":
        raise ValueError("The QUMOND relink did not pass its build check")
    relink_records = entries(manifest)
    for name in ("parent.sha256", "binary.sha256", "unchanged.sha256", "compile.txt", "link.txt"):
        check_recorded_file(relink / name, relink_records[name])

    [(parent_manifest, parent_hash)] = entries(relink / "parent.sha256").items()
    parent_manifest = Path(parent_manifest)
    if parent_manifest.parent.parent != builds or parent_manifest.name != "artifacts.sha256":
        raise ValueError("The QUMOND relink names a parent outside the verified builds")
    check_recorded_file(parent_manifest, parent_hash)
    original = parent_manifest.parent
    parent_records = entries(parent_manifest)
    for name in ("objects.sha256", "make.log"):
        check_recorded_file(original / name, parent_records[name])
    link = entries(relink / "binary.sha256")
    if [parent_records[relink_binary], link[relink_binary]] != binaries:
        raise ValueError("The QUMOND run binaries differ from the original and relinked builds")
    check_recorded_file(relink / INITIAL_OBJECT, link[INITIAL_OBJECT])
    for build, source_digest in zip((original, relink), INITIAL_SOURCE_DIGESTS, strict=True):
        check_recorded_file(build / INITIAL_REFINEMENT, source_digest)

    original_objects = entries(original / "objects.sha256")
    original_initial = original_objects.pop(INITIAL_OBJECT)
    unchanged = entries(relink / "unchanged.sha256")
    if original_objects != unchanged or original_initial == link[INITIAL_OBJECT]:
        raise ValueError("The QUMOND relink does not isolate the initial refinement object")
    commands = (original / "make.log").read_text().splitlines()
    for name, expression in (
            ("compile.txt", r"^mpiifx .* -c ../patch/cuRamses/init_refine[.]f90 -o init_refine[.]o$"),
            ("link.txt", r"^mpiifx .* -o ramses_final3d ")):
        expected = [line for line in commands if re.search(expression, line)]
        if len(expected) != 1 or expected != (relink / name).read_text().splitlines():
            raise ValueError("The QUMOND relink changed the compiler or linker command")
    for run in (coarse, fine):
        text = (run / "effective.nml").read_text()
        clock = re.findall(r"(?im)^\s*(?:nremap|remap_thresh)\s*=\s*(\S+)", text)
        if len(clock) != 2 or any(float(value.lower().replace("d", "e")) != 0 for value in clock):
            raise ValueError("The QUMOND pair must keep runtime remapping disabled")
    if [initial_balance_marker(run) for run in (coarse, fine)] != [0, 1]:
        raise ValueError("The QUMOND runs do not demonstrate the recorded fresh-start balance option")
    return dict(mode="qumond_initial_amr_balance_relink", sha256=dict(l12=binaries[0], l13=binaries[1]),
                build=str(relink), build_manifest_sha256=records[1][str(manifest)],
                original_build=str(original), initial_object=INITIAL_OBJECT, unchanged_objects=len(unchanged))


def restart_parent(run, model, level, *, target="z71", lineage=None):
    """Check the restart chain back to the common-input checkpoint."""
    if lineage is None:
        lineage = history(run.parent, target, model, run.name.rsplit("_", 1)[1], initial_level=level)
    number, ancestry = lineage
    if ancestry[0] != (target, run):
        raise ValueError(f"Unexpected {target} restart path in {run}")

    transport = None
    for offset, ((phase, child), (prior_phase, parent)) in enumerate(zip(ancestry, ancestry[1:])):
        policy = json.loads((child / "policy.json").read_text())
        marker = f"G451_L{level}_{prior_phase.upper()}_VERIFIED {model}"
        output = number - offset
        if (Path(policy["parent"]) != parent or policy["parent_marker"] != marker
                or (policy["input_number"], policy["output_number"]) != (output - 1, output)
                or not at_epoch(phase, policy["scheduled_aout"], initial_level=level)):
            raise ValueError(f"Unexpected {target} restart provenance in {child}")
        if transport is None:
            transport = policy["hydro_transport"]
        expected = transport
        if target in LLF_EPOCHS:
            late = phase.split("-", 1)[0] in LLF_EPOCHS
            expected = ["'llf'", "9"] if late else ["'hllc'", "1"]
        if expected != policy["hydro_transport"]:
            raise ValueError(f"Unexpected {target} hydro transport at {child}")
        if (parent / "FAILED").exists() or (parent / "COMPLETE").read_text().strip() != marker:
            raise ValueError(f"Unverified checkpoint in {parent}")
        subprocess.run(["sha256sum", "--strict", "--status", "-c", "artifacts.sha256"], cwd=parent, check=True)
        record = entries(child / "inputs.sha256")
        parent_manifest = parent / "checkpoint.sha256"
        check_recorded_file(parent_manifest, record[str(parent_manifest)])
        summary = json.loads((parent / "summary.json").read_text())
        if (summary["model"] != model or summary["step"] != policy["start_step"]
                or not at_epoch(prior_phase, summary["aexp"], initial_level=level)
                or not math.isclose(summary["aexp"], policy["start_aexp"], rel_tol=1e-11)
                or summary["aexp"] >= policy["scheduled_aout"]):
            raise ValueError("The restart clock differs from its recorded initial checkpoint")
        for i in range(8, level+1):
            if not (child / f"ic{i}").samefile(parent / f"ic{i}"):
                raise ValueError(f"The {target} restart changed the L{i} initial fields")
    return ancestry[-1][1], transport


def verify_qumond_relink(run, original, pin, records, proof, release_name, marker):
    """Check the exact QUMOND binary and its link to the verified first run."""
    release = run.parent.parent / "builds" / release_name
    check_recorded_file(run / proof, records[proof])
    if (run / proof).read_bytes() != pin.read_bytes():
        raise ValueError("The restart used a different QUMOND relink proof")
    pins = entries(pin)
    for name in ("COMPLETE", "ramses_final3d", "baseline.sha256", "verification.json", "parents.sha256"):
        check_recorded_file(release / name, pins[name])
    if (release / "COMPLETE").read_text().strip() != marker:
        raise ValueError("The QUMOND relink did not pass its release check")
    if (entries(release / "baseline.sha256")["ramses_final3d"] != original["sha256"]["l13"]
            or records["ramses_final3d"] != pins["ramses_final3d"]):
        raise ValueError("The QUMOND relink does not join the two recorded binaries")
    ancestry = entries(release / "parents.sha256")
    old_manifest = Path(original["build"]) / "artifacts.sha256"
    if ancestry.get(str(old_manifest)) != original["build_manifest_sha256"]:
        raise ValueError("The QUMOND replacement names a different initial relink")
    for name, checksum in ancestry.items():
        check_recorded_file(Path(name), checksum)
    return dict(release=str(release), sha256=pins["ramses_final3d"], proof_sha256=digest(pin))


def verify_lcdm_restart(runs, original, pin):
    """The same initializer and the same HDF5 reader must serve both resolutions."""
    initial, reader = "g451_capped_reader_l_1911552", "g451_live_reader_l_1897471"
    builds = runs[0].parent.parent / "builds"
    pins = entries(pin)
    binary = "source/bin/ramses_final3d"
    expected = {f"{b}/{f}" for b in (initial, reader) for f in ("artifacts.sha256", binary)}
    if pins.keys() != expected:
        raise ValueError("Incomplete LCDM reader provenance")
    for name, checksum in pins.items():
        check_recorded_file(builds / name, checksum)
    start, restart = (pins[f"{b}/{binary}"] for b in (initial, reader))
    if (original["mode"] != "identical" or original["sha256"] != dict(l12=start, l13=start)
            or start == restart or (builds / reader / "COMPLETE").read_text().strip() != "G451_LIVE_BUILT_l"):
        raise ValueError("Unexpected LCDM initializer or restart build")
    proof = digest(pin)
    for run in runs:
        recorded = entries(run / "inputs.sha256")
        if (run.parent.parent / "builds" != builds or recorded.get("ramses_final3d") != restart
                or recorded.get("g451_lcdm_restart.sha256") != proof):
            raise ValueError(f"Unverified LCDM restart binary or proof in {run}")
        check_recorded_file(run / "g451_lcdm_restart.sha256", proof)
        check_recorded_file(run / "ramses_final3d", restart)
    return dict(mode="lcdm_common_hdf5_reader", initial=original, sha256=dict(l12=restart, l13=restart),
                proof_sha256=proof, release=str(builds / reader))


def verify_restart_executables(model, coarse, fine, original, *, pin=Path("g451_l13_q_cooling.sha256"),
                               lcdm_pin=Path("g451_lcdm_restart.sha256"),
                               birth_sync_pin=Path("g451_l13_q_birth_sync.sha256"), later_low=(), later=()):
    if model == "l":
        return verify_lcdm_restart((coarse, fine, *later_low, *later), original, lcdm_pin)
    records = [entries(run / "inputs.sha256") for run in (coarse, fine)]
    binaries = [record["ramses_final3d"] for record in records]
    for run, binary in zip((coarse, fine), binaries, strict=True):
        check_recorded_file(run / "ramses_final3d", binary)
    if binaries[0] != original["sha256"]["l12"]:
        raise ValueError("The L12 restart changed its executable")
    for level, later_runs, binary in zip((12, 13), (later_low, later), binaries, strict=True):
        for run in later_runs:
            if entries(run / "inputs.sha256").get("ramses_final3d") != binary:
                raise ValueError(f"The later L{level} restart changed its executable in {run}")
            check_recorded_file(run / "ramses_final3d", binary)
    result = dict(mode="continued_epoch_executables", initial=original, sha256=dict(zip(("l12", "l13"), binaries, strict=True)))
    if binaries[1] != original["sha256"]["l13"]:
        replacements = {
            "birth_sync": (birth_sync_pin, "g451_l13_q_birth_sync_1916390", "G451_L13_Q_BIRTH_SYNC_BINARY_VERIFIED"),
            "cooling": (pin, "g451_l13_q_cooling_1915893", "G451_L13_Q_COOLING_BINARY_VERIFIED"),
        }
        present = [name for name in replacements if f"{name}_binary.sha256" in records[1]]
        if model != "q" or len(present) != 1 or original["mode"] != "qumond_initial_amr_balance_relink":
            raise ValueError("The L13 restart changed its executable without an audited QUMOND replacement")
        name, = present
        selected_pin, release, marker = replacements[name]
        result["mode"] = f"qumond_{name}_relink"
        result[name] = verify_qumond_relink(fine, original, selected_pin, records[1],
                                           f"{name}_binary.sha256", release, marker)
    return result


def field_on_spheres(path, centre, directions, box):
    offsets = RADII[:, None, None] * directions[None, :, :] / box
    points = np.minimum((centre + offsets.reshape(-1, 3)) % 1., np.nextafter(1., 0.))
    with h5py.File(path) as snap:
        hdr = snap["header"].attrs
        units = physical_units(path, *(hdr[name].item() for name in
                               ("aexp", "boxlen_ini", "h0", "omega_m")))
        np.testing.assert_allclose(units.box_kpc, box, rtol=1e-11, atol=0)
        levels, rows, forces = leaf_forces(
            snap, np.vstack((centre, points)), hdr["levelmin"].item(), hdr["nlevelmax"].item())
    factor = units.box_kpc * M_PER_KPC / units.time_seconds**2
    shape = len(RADII), len(directions)
    relative_force = (forces[1:] - forces[0]).reshape(*shape, 3) * factor
    addresses = np.column_stack((levels[1:], rows[1:])).reshape(*shape, 2)
    centre_leaf = (levels[0], rows[0])
    return relative_force, addresses, centre_leaf, forces[0] * factor


def force_comparison(coarse, fine, directions, weights, box):
    results = []
    for i, radius in enumerate(RADII):
        arrays = [branch[0][i] for branch in (coarse, fine)]
        inward = [-float(weights @ np.sum(g * directions, axis=1)) for g in arrays]
        delta = arrays[0] - arrays[1]
        rms = float(np.sqrt(weights @ np.sum(delta**2, axis=1)))
        norm = float(np.sqrt(weights @ np.sum(arrays[1]**2, axis=1)))
        support = {}
        for name, (_, leaves, centre_leaf, _) in zip(("l12", "l13"), (coarse, fine), strict=True):
            cells = leaves[i]
            max_width = float(box / np.exp2(cells[:, 0].min()))
            overlap = int(np.sum(np.all(cells == centre_leaf, axis=1)))
            support[name] = dict(max_leaf_width_kpc=max_width, centre_leaf_samples=overlap,
                                 distinct_leaves=len(np.unique(cells, axis=0)),
                                 resolved=bool(radius >= 2 * max_width and overlap == 0))
        results.append(dict(radius_kpc=float(radius), sample_support=support,
                            resolved_in_both=all(s["resolved"] for s in support.values()),
                            inward_l12_m_s2=inward[0], inward_l13_m_s2=inward[1],
                            vector_difference_rms_m_s2=rms, l13_vector_rms_m_s2=norm,
                            vector_difference_over_l13_rms=rms / norm if norm else None))
    return results


def region_differences(mass, tag, masks):
    result = {}
    for name, mask in masks.items():
        low, high = mass[:, mask]
        tracer_totals = tag[:, mask].sum(axis=1)
        gas_totals = mass[:, mask].sum(axis=1)
        fractions = tracer_totals / gas_totals
        result[name] = dict(parent_cells=int(mask.sum()), l12_density_over_box_mean=float(low.mean()),
                            l13_density_over_box_mean=float(high.mean()),
                            l12_minus_l13_mass_fraction=float(low.sum() / high.sum() - 1),
                            density_difference_rms_over_box_mean=float(np.sqrt(np.mean((low - high)**2))),
                            l12_tracer_weighted_mass=float(tracer_totals[0]),
                            l13_tracer_weighted_mass=float(tracer_totals[1]),
                            l12_tracer_gas_mass_fraction=float(fractions[0]),
                            l13_tracer_gas_mass_fraction=float(fractions[1]))
    return result


def comparison_inputs(model, coarse, fine, staged, phase):
    runs, levels = (coarse, fine), (12, 13)
    if phase == "epoch":
        numbers = (1, 1)
        shared = common_initial_fields(coarse, fine, staged)
        executable = verify_executables(model, coarse, fine)
    else:
        lineages = [history(run.parent, phase, model, run.name.rsplit("_", 1)[1], initial_level=level)
                    for run, level in zip(runs, levels, strict=True)]
        verified = [restart_parent(run, model, level, target=phase, lineage=lineage)
                    for run, level, lineage in zip(runs, levels, lineages, strict=True)]
        parents, transports = zip(*verified, strict=True)
        shared = common_initial_fields(*parents, staged)
        inputs = staged.parent / "artifacts.sha256"
        check_recorded_file(inputs, entries(parents[1] / "inputs.sha256")[str(inputs)])
        if transports[0] != transports[1]:
            raise ValueError(f"The {phase} restarts use different hydro transports")
        original = verify_executables(model, *parents)
        low, high = ([path for _, path in reversed(ancestry[:-1])] for _, ancestry in lineages)
        executable = verify_restart_executables(model, low[0], high[0], original,
                                                later_low=low[1:], later=high[1:])
        executable["l12_restarts"] = [str(path) for path in low]
        executable["l13_restarts"] = [str(path) for path in high]
        numbers = [number for number, _ in lineages]

    checkpoints = [verify_snapshot(run, f"G451_L{level}_{phase.upper()}_VERIFIED {model}", output)
                   for run, level, output in zip(runs, levels, numbers, strict=True)]
    return checkpoints, shared, executable


REPLAY_OUTPUTS = {
    "epoch": ("G451_EPOCH_VERIFIED", 1),
    "z71": ("G451_RESUMED_VERIFIED", 2),
    "z49": ("G451_STEP621_VERIFIED", 4),
}


def compare_model(model, coarse, fine, staged, phase="epoch"):
    replay = staged is None
    epoch = EPOCHS[phase]
    if replay:
        shared = []
        executable = {"mode": "same_checkpoint_replay"}
        marker, output = REPLAY_OUTPUTS[phase]
        checkpoints = [verify_snapshot(coarse, f"{marker} {model}", output)] * 2
    else:
        checkpoints, shared, executable = comparison_inputs(model, coarse, fine, staged, phase)
    paths = [path for path, _ in checkpoints]
    ids, masks, lookup = registration("parent_cells.csv.gz")
    measured = [measure(path, model, ids, masks, lookup) for path in paths]
    mass, tag, state = zip(*measured, strict=True)
    low, high = state
    np.testing.assert_allclose([low["aexp"], high["aexp"]], epoch, rtol=1e-11, atol=0)
    box = high["box_kpc"]
    np.testing.assert_allclose(low["box_kpc"], box, rtol=1e-11, atol=0)
    # Anchor both fields at the fine mesh's maximum hydrogen density inside
    # the 175-cell progenitor intersection. Padded zoom cells cannot set it.
    centre = np.asarray(high["peaks"]["intersection"]["xyz_box"])
    directions, weights = quadrature(24)
    fields = [field_on_spheres(p, centre, directions, box) for p in paths]
    shells = force_comparison(*fields, directions, weights, box)
    if replay:
        np.testing.assert_array_equal(*mass)
        np.testing.assert_array_equal(*tag)
        np.testing.assert_array_equal(fields[0][0], fields[1][0])
        np.testing.assert_array_equal(fields[0][1], fields[1][1])
    return dict(snapshots=[str(p) for p in paths], manifest_digests=[sha for _, sha in checkpoints],
                shared_l12_fields=shared, executables=executable, l12=low, l13=high, anchor_box=centre.tolist(),
                intersection_peak_separation_kpc=float(separation_kpc(
                    low["peaks"]["intersection"]["xyz_box"], centre, box)),
                centre_accelerations_m_s2=[branch[3].tolist() for branch in fields],
                region_differences=region_differences(np.array(mass), np.array(tag), masks),
                sphere_samples=len(directions), shells=shells)


def streaming_contrast_change(coarse, fine):
    """Compare numerical changes only where both models stream at both resolutions."""
    if (not math.isclose(coarse["aexp"], fine["aexp"], rel_tol=1e-11)
            or coarse["proper_radii_kpc"] != fine["proper_radii_kpc"]):
        raise ValueError("The stellar profiles must use the same epoch and radii")
    low = {row["radius_kpc"]: row["q_minus_l_dex"] for row in coarse["common_streaming_rings"]}
    result = []
    for row in fine["common_streaming_rings"]:
        radius = row["radius_kpc"]
        if radius not in low:
            continue
        lower, higher = low[radius], row["q_minus_l_dex"]
        # Background acceleration can reverse the sign of the relative
        # force at only one resolution. Its logarithm then has no value.
        required = {"gravity", "rotation"}
        if not required <= lower.keys() or not required <= higher.keys():
            raise ValueError("Both resolutions require gravity and rotation residuals")
        if (lower.keys() ^ higher.keys()) - {"relative_gravity"}:
            raise ValueError("Unexpected difference between RAR channels")
        change = {name: dict(fine=value["fine"] - lower[name]["fine"],
                             min=value["min"] - lower[name]["max"],
                             max=value["max"] - lower[name]["min"])
                  for name, value in higher.items() if name in lower}
        result.append(dict(radius_kpc=radius, q_minus_l_at_l12_dex=lower,
                           q_minus_l_at_l13_dex=higher, l13_minus_l12_dex=change))
    return result


def stellar_centre_match(coarse, fine, box_kpc):
    """Check the selected pair within one cosmology using every framed association."""
    levels = {"l12": coarse, "l13": fine}
    missing = [level for level, row in levels.items()
               if not row.get("selected") or row["selected"].get("centre_box") is None
               or not row.get("stellar_centres")]
    if missing:
        return dict(status="missing_stellar_centre", missing_levels=missing)

    left, right = coarse["selected"], fine["selected"]
    separation = float(separation_kpc(left["centre_box"], right["centre_box"], box_kpc))
    # Require the spheres inscribed in the two tracer cubes to overlap.
    # This bound also applies when each catalogue has only one candidate.
    widths = [row["g451_gas_aperture"]["half_width_proper_kpc"] for row in (left, right)]
    if not all(0 < width < box_kpc / 2 for width in widths) or not math.isfinite(separation):
        raise ValueError("Invalid G451 stellar aperture or separation")
    limit = sum(widths)
    result = dict(separation_proper_kpc=separation, overlap_limit_proper_kpc=limit)
    nearest = {}
    for level, other in (("l12", right), ("l13", left)):
        row = levels[level]
        candidates = row["stellar_centres"]
        # Stellar IDs are local to each run and cannot link two resolutions.
        selected = candidates.index(row["selected"])
        distances = separation_kpc([c["centre_box"] for c in candidates], other["centre_box"], box_kpc)
        if not np.isfinite(distances).all():
            raise ValueError("Invalid G451 candidate separation")
        closest = float(distances.min())
        tied = np.isclose(distances, closest, rtol=1e-12, atol=64 * np.finfo(float).eps * box_kpc)
        nearest[level] = dict(distance_proper_kpc=closest, candidates=int(tied.sum()),
                              includes_selected=bool(tied[selected]))
    result["nearest_in_catalogue"] = nearest
    if separation >= limit:
        return dict(result, status="disjoint_inscribed_spheres")
    if any(side["candidates"] != 1 for side in nearest.values()):
        return dict(result, status="ambiguous_nearest_centre")
    if not all(side["includes_selected"] for side in nearest.values()):
        return dict(result, status="different_nearest_centre")
    return dict(result, status="matched")


def stellar_resolution(models, phase):
    """Compare the two resolutions only for spatially matched stellar associations."""
    from g451_equal_acceleration import resolution_contrast
    from g451_rar_epoch import L13_RADII_KPC, paired_epoch

    profiles = {}
    for index, level in enumerate(("l12", "l13")):
        snapshots = {model: Path(row["snapshots"][index]) for model, row in models.items()}
        measurements = dict(stage=f"{level}-{phase}", models={model: row[level] for model, row in models.items()})
        profiles[level] = paired_epoch(snapshots, measurements, radii=L13_RADII_KPC)
    matches = {model: stellar_centre_match(profiles["l12"]["models"][model],
                                          profiles["l13"]["models"][model], data["l13"]["box_kpc"])
               for model, data in models.items()}
    if any(match["status"] != "matched" for match in matches.values()):
        missing = any(match["status"] == "missing_stellar_centre" for match in matches.values())
        return dict(status="no_common_resolved_stellar_radii" if missing else "unverified_stellar_match",
                    stellar_centre_matches=matches, shared_resolved_radii=[], profiles=profiles,
                    equal_acceleration=dict(status="no_common_stellar_streaming" if missing
                                            else "unverified_stellar_match", comparisons=[]),
                    scope="The individual profiles describe independently selected associations only.")
    rows = streaming_contrast_change(profiles["l12"], profiles["l13"])
    return dict(status="measured" if rows else "no_common_resolved_stellar_radii",
                stellar_centre_matches=matches, shared_resolved_radii=rows, profiles=profiles,
                equal_acceleration=resolution_contrast(profiles["l12"], profiles["l13"]),
                scope=("Within each cosmology the selected stellar centres are unique mutual nearest "
                       "neighbours with overlapping spheres inscribed in their tracer apertures. "
                       "Changes with resolution refer to the QUMOND minus Lambda CDM RAR difference "
                       "in these stellar frames. Ranges span the finite source reconstructions."))


def main(mode, stage, *runs):
    action, _, target = mode.partition("-")
    phase = target or "epoch"
    replay = action == "replay"
    epochs = REPLAY_OUTPUTS if replay else (*REPLAY_OUTPUTS, *LLF_EPOCHS)
    if len(runs) != 4 or action not in ("compare", "replay") or phase not in epochs:
        raise ValueError("Expected two checkpoint paths per model at a supported epoch")
    epoch = EPOCHS[phase]
    same_paths = [a == b for a, b in zip(runs[::2], runs[1::2], strict=True)]
    if same_paths != [replay] * 2:
        raise ValueError("Each replay repeats a snapshot. Each science pair has distinct inputs.")
    with ProcessPoolExecutor(max_workers=2) as pool:
        tasks = {
            model: pool.submit(compare_model, model, Path(low), Path(high),
                               None if replay else Path(stage) / model, phase)
            for model, low, high in zip("lq", runs[::2], runs[1::2], strict=True)
        }
        models = {model: job.result() for model, job in tasks.items()}
    result = dict(mode=mode, aexp=epoch, redshift=1 / epoch - 1, models=models)
    if not replay:
        lcdm, qumond = (models[model]["region_differences"] for model in "lq")
        contrasts = {}
        for name in lcdm:
            differences = {}
            for level in ("l12", "l13"):
                key = f"{level}_tracer_gas_mass_fraction"
                differences[level] = qumond[name][key] - lcdm[name][key]
            contrasts[name] = dict(q_minus_l=differences, l13_minus_l12=differences["l13"] - differences["l12"])
        result["tracer_gas_mass_fraction_contrast"] = contrasts
        if phase in ("z49", *LLF_EPOCHS):
            result["stellar_rar_resolution"] = stellar_resolution(models, phase)
    with open("comparison.json", "x") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
