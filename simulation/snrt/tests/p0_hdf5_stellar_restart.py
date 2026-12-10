"""P0.3 HDF5 stellar restart-state contract test.

This is a bounded schema/bitwise test.  By default it verifies the serialized
contract and legacy fail-closed behavior using a synthetic particle group and
does not mutate durable evidence.  With ``--fortran-runtime`` it additionally
launches the linked HDF5 production binary in temporary fixture directories.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
from tempfile import TemporaryDirectory

import h5py
import numpy as np


ROOT = Path(__file__).resolve().parents[3]
BACKUP = ROOT / "patch" / "lagRamses" / "backup_hdf5.f90"
RESTORE = ROOT / "patch" / "lagRamses" / "restore_hdf5.f90"
EVIDENCE = ROOT / "simulation" / "snrt" / "data" / "p0_hdf5_stellar_restart_contract.json"

SCHEMA_VERSION = 1
RELEASE_FIELDS = ("tpp", "mp0", "indtab")
M5_PAYLOAD_HEADER = 4
M5_PRIMARY_GROUPS = 9
M5_STORAGE_STRIDE = 80
CHIMES_HDF5_SPECIES_OFFSET = 29


def _synthetic_arrays() -> dict[str, np.ndarray]:
    return {
        "birth_epoch": np.array([0.0, -0.0, 0.25, 3.5], dtype=np.float64),
        "mass": np.array([1.0, 2.0, 3.0, 4.0], dtype=np.float64),
        "tpp": np.array([0.0, 1.0e-15, 0.125, 2.75], dtype=np.float64),
        "mp0": np.array([8.0, 16.0, 32.0, 64.0], dtype=np.float64),
        "indtab": np.array([0.0, 0.125, 1.0, 2.5], dtype=np.float64),
    }


def _write_synthetic_checkpoint(path: Path, include_release_state: bool) -> None:
    arrays = _synthetic_arrays()
    with h5py.File(path, "w") as handle:
        particles = handle.create_group("particles")
        particles.attrs["stellar_state_schema_version"] = SCHEMA_VERSION
        for name in ("birth_epoch", "mass"):
            particles.create_dataset(name, data=arrays[name])
        if include_release_state:
            for name in RELEASE_FIELDS:
                particles.create_dataset(name, data=arrays[name])


def _read_and_validate(path: Path) -> dict[str, bytes]:
    with h5py.File(path, "r") as handle:
        particles = handle["particles"]
        if "stellar_state_schema_version" not in particles.attrs:
            raise RuntimeError("missing stellar_state_schema_version")
        version = int(particles.attrs["stellar_state_schema_version"])
        if version != SCHEMA_VERSION:
            raise RuntimeError(f"unsupported stellar state schema {version}")
        missing = [name for name in RELEASE_FIELDS if name not in particles]
        if missing:
            raise RuntimeError("missing stellar release fields: " + ",".join(missing))
        return {name: np.asarray(particles[name], dtype=np.float64).tobytes() for name in RELEASE_FIELDS}


def _write_legacy_compatibility_table(path: Path) -> None:
    """Write the tiny legacy table required only by init_part startup."""
    elements = ("H", "He", "C", "N", "O", "Ne", "Mg", "Si", "S", "Ca", "Fe")
    rows = []
    for age in (0.0, 1.0e9):
        rows.append([age, 0.0, 0.0, 0.0, 0.0] + [0.0] * len(elements))
    lines = [
        f"{'nmetal =':<8}{1:10d}",
        f"{'nsteps =':<8}{len(rows):10d}",
        f"{'nelt':<11}{len(elements):10d}",
        f"{'elements':<15}" + "".join(f"{element:>3}" for element in elements),
        " " + f"{0.0:16.5E}",
    ]
    lines.extend("".join(f"{value:19.11E}" for value in row) for row in rows)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_ascii_particle_ic(path: Path) -> None:
    """Write a tiny non-empty particle IC for the linked writer fixture."""
    rows = (
        "0.0 0.0 0.0 0.0 0.0 0.0 1.0",
        "1.0 0.0 0.0 0.0 0.0 0.0 2.0",
        "0.0 1.0 0.0 0.0 0.0 0.0 3.0",
    )
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")


def _read_fortran_records(path: Path) -> list[bytes]:
    """Read the small native sequential-unformatted particle file."""
    records = []
    with path.open("rb") as handle:
        while True:
            marker = handle.read(4)
            if not marker:
                break
            if len(marker) != 4:
                raise RuntimeError(f"truncated Fortran record marker in {path}")
            size = struct.unpack("<i", marker)[0]
            if size < 0:
                raise RuntimeError(f"unexpected chained Fortran record in {path}")
            payload = handle.read(size)
            if len(payload) != size:
                raise RuntimeError(f"truncated Fortran record payload in {path}")
            closing = handle.read(4)
            if len(closing) != 4 or struct.unpack("<i", closing)[0] != size:
                raise RuntimeError(f"invalid Fortran record trailer in {path}")
            records.append(payload)
    return records


def _run_binary(
    binary: Path,
    namelist: Path,
    run_directory: Path,
    nproc: int = 1,
) -> subprocess.CompletedProcess[str]:
    environment = os.environ.copy()
    environment.update(
        {
            "I_MPI_FABRICS": "shm",
            "I_MPI_PIN": "0",
            "OMP_NUM_THREADS": "1",
            "OMP_PROC_BIND": "false",
            "OMP_WAIT_POLICY": "passive",
        }
    )
    environment.pop("PHASE0_YIELD_TABLE", None)
    return subprocess.run(
        ["mpirun", "-np", str(nproc), str(binary), str(namelist)],
        cwd=run_directory,
        env=environment,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        timeout=180,
    )


def _read_part_descriptor(path: Path) -> list[tuple[int, str, str]]:
    """Read the native particle descriptor emitted beside a binary output."""
    entries = []
    pattern = re.compile(r"^\s*(\d+)\s*,\s*([^,]+?)\s*,\s*([?bhiqfd])\s*$")
    for line in path.read_text(encoding="utf-8").splitlines():
        match = pattern.match(line)
        if match:
            entries.append((int(match.group(1)), match.group(2).strip(), match.group(3)))
    if not entries:
        raise AssertionError(f"particle descriptor has no variable records: {path}")
    return entries


def _binary_release_values(
    binary_output: Path,
    descriptor: Path,
    records: list[bytes],
) -> tuple[dict[str, list[float]], list[str], dict[str, int]]:
    """Map release fields through observed descriptor indices, not constants."""
    entries = _read_part_descriptor(descriptor)
    by_name = {name: (ivar, kind) for ivar, name, kind in entries}
    missing = [name for name in RELEASE_FIELDS if name not in by_name]
    if missing:
        raise AssertionError(f"binary descriptor lacks release fields {missing}: {descriptor}")
    values = {}
    record_indices = {}
    for name in RELEASE_FIELDS:
        ivar, kind = by_name[name]
        if kind != "d":
            raise AssertionError(f"binary release field {name} has unexpected type {kind}")
        # Eight header records precede descriptor ivar=1 in backup_part.
        record_index = 8 + ivar - 1
        if record_index >= len(records):
            raise AssertionError(
                f"descriptor ivar {ivar} for {name} exceeds {len(records)} records in {binary_output}"
            )
        values[name] = np.frombuffer(records[record_index], dtype="<f8").copy().tolist()
        record_indices[name] = record_index
    ordered = [name for _, name, _ in sorted(entries) if name in RELEASE_FIELDS]
    if ordered != list(RELEASE_FIELDS):
        raise AssertionError(f"binary release descriptor order={ordered}, expected={list(RELEASE_FIELDS)}")
    return values, ordered, record_indices


def _binary_provenance(binary: Path) -> dict[str, object]:
    digest = hashlib.sha256()
    with binary.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    stat = binary.stat()
    return {
        "path": str(binary),
        "sha256": digest.hexdigest(),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "source_inputs": _source_provenance(),
    }


def _source_provenance() -> dict[str, object]:
    """Bind the linked binary evidence to the restart source files and git state."""
    source_paths = (
        ROOT / "patch" / "cuRamses" / "ramses_hdf5_io.f90",
        ROOT / "patch" / "lagRamses" / "restore_hdf5.f90",
        ROOT / "patch" / "lagRamses" / "backup_hdf5.f90",
        ROOT / "patch" / "cuRamses" / "output_part.f90",
        ROOT / "bin" / "Makefile",
    )
    source_hashes = {}
    for path in source_paths:
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        source_hashes[str(path.relative_to(ROOT))] = digest.hexdigest()
    head = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
    ).strip()
    status = subprocess.check_output(
        ["git", "status", "--short"], cwd=ROOT, text=True
    ).splitlines()
    return {
        "git_head": head,
        "worktree_dirty": bool(status),
        "git_status_short": status,
        "sha256": source_hashes,
    }


def _rewrite_checkpoint_for_same_ncpu(path: Path, ncpu: int) -> None:
    """Make a bounded metadata-only ncpu=2 view of a one-rank fixture."""
    with h5py.File(path, "r+") as handle:
        header = handle["header"]
        header.attrs["ncpu"] = ncpu
        particles = handle["particles"]
        old_counts = np.asarray(particles["npart_per_cpu"][...], dtype=np.int32)
        if old_counts.size != 1:
            raise AssertionError(f"fixture expected one original particle-count entry, got {old_counts}")
        del particles["npart_per_cpu"]
        particles.create_dataset(
            "npart_per_cpu", data=np.array([2, 1], dtype=np.int32)
        )
        grid_datasets = []
        def collect(name: str, item: object) -> None:
            if isinstance(item, h5py.Dataset) and name.rsplit("/", 1)[-1] == "ngrid_per_cpu":
                grid_datasets.append(name)
        handle.visititems(collect)
        for name in grid_datasets:
            values = np.asarray(handle[name][...], dtype=np.int32)
            if values.size != 1:
                raise AssertionError(f"fixture expected one original grid-count entry for {name}")
            del handle[name]
            handle.create_dataset(
                name, data=np.array([int(values[0]), 0], dtype=np.int32)
            )


def _materialize_sink_payload(path: Path, levelmin: int, nlevelmax: int) -> None:
    """Install one self-consistent sink row for the linked restart fixture."""
    with h5py.File(path, "r+") as handle:
        sinks = handle.require_group("sinks")
        sinks.attrs["nsink"] = 1
        sinks.attrs["nindsink"] = 1
        sinks.attrs["levelmin"] = levelmin
        sinks.attrs["nlevelmax"] = nlevelmax
        integer_fields = {"idsink": np.array([1], dtype=np.int32)}
        double_fields = {
            "msink": 1.0,
            "tsink": 0.0,
            "dMsmbh": 0.0,
            "dMBH_coarse": 0.0,
            "dMEd_coarse": 0.0,
            "Esave": 0.0,
            "spinmag": 0.0,
            "eps_sink": 0.1,
        }
        for dimension in range(1, 4):
            double_fields[f"xsink_{dimension}"] = 0.5
            double_fields[f"vsink_{dimension}"] = 0.0
            double_fields[f"jsink_{dimension}"] = 0.0
            double_fields[f"bhspin_{dimension}"] = 0.0
        for name, values in integer_fields.items():
            if name in sinks:
                del sinks[name]
            sinks.create_dataset(name, data=values)
        for name, value in double_fields.items():
            if name in sinks:
                del sinks[name]
            sinks.create_dataset(name, data=np.array([value], dtype=np.float64))
        for statistic in range(1, 2 * 3 + 2):
            for level in range(levelmin, nlevelmax + 1):
                name = f"sink_stat_{statistic}_{level}"
                if name in sinks:
                    del sinks[name]
                sinks.create_dataset(name, data=np.zeros(1, dtype=np.float64))


def _first_dataset_named(path: Path, basename: str) -> str:
    matches: list[str] = []
    with h5py.File(path, "r") as handle:
        def collect(name: str, item: object) -> None:
            if isinstance(item, h5py.Dataset) and name.rsplit("/", 1)[-1] == basename:
                matches.append(name)
        handle.visititems(collect)
    if not matches:
        raise AssertionError(f"checkpoint contains no {basename} dataset: {path}")
    return sorted(matches)[0]


def _run_fortran_hdf5_roundtrip(root: Path) -> dict[str, object]:
    """Exercise the linked HDF5 writer and reader on a tiny sink fixture."""
    binary = ROOT / "bin" / "ramses_final3d"
    if not binary.is_file() or not os.access(binary, os.X_OK):
        raise RuntimeError(f"HDF5-enabled production binary is unavailable: {binary}")
    if shutil.which("mpirun") is None:
        raise RuntimeError("mpirun is unavailable for the linked HDF5 runtime check")

    source_nml = ROOT / "tests" / "sink" / "stellar-HII" / "stellar-HII.nml"
    source_ic_sink = ROOT / "tests" / "sink" / "stellar-HII" / "ic_sink"
    with TemporaryDirectory(prefix="p0h5_", dir=ROOT / "build") as temporary_directory:
        run_root = Path(temporary_directory)
        continuous = run_root / "c"
        restart = run_root / "r"
        continuous.mkdir()
        restart.mkdir()
        shutil.copy2(source_ic_sink, continuous / "ic_sink")
        _write_ascii_particle_ic(continuous / "ic_part")

        table_path = continuous / "legacy_compatibility_yields.dat"
        _write_legacy_compatibility_table(table_path)
        namelist_text = source_nml.read_text(encoding="utf-8")
        # ``stellar`` is not a RUN_PARAMS variable in the active lagRamses
        # namelist; sink=True is sufficient to allocate the release arrays
        # for this serialization fixture.  Keep RT disabled so this remains
        # a small HDF5 particle test.
        namelist_text = namelist_text.split("&RT_PARAMS", 1)[0]
        namelist_text = namelist_text.replace(
            "&INIT_PARAMS\n", "&INIT_PARAMS\nfiletype='ascii'\ninitfile(1)='.'\n", 1
        )
        namelist_text = namelist_text.replace("stellar=.true.\n", "", 1)
        namelist_text = namelist_text.replace(
            "radiation_transport='ramses_rt'", "radiation_transport='none'", 1
        )
        namelist_text = namelist_text.replace("nremap=10", "nremap=0", 1)
        namelist_text = namelist_text.replace("levelmin=6", "levelmin=4", 1)
        namelist_text = namelist_text.replace("levelmax=8", "levelmax=4", 1)
        namelist_text = namelist_text.replace("ngridmax=350000", "ngridmax=1000", 1)
        namelist_text = namelist_text.replace("npartmax=50000", "npartmax=100", 1)
        namelist_text = namelist_text.replace("nlevelmax_sink=7", "nlevelmax_sink=4", 1)
        namelist_text = namelist_text.replace(
            "noutput=1\ntout=0.18",
            "noutput=1\ntout=0.18\ninformat='hdf5'\noutformat='hdf5'\nfoutput=1000000\nfbackup=1000000",
            1,
        )
        namelist_text = namelist_text.replace(
            "&COOLING_PARAMS",
            f"&PHYSICS_PARAMS\nyieldtablefilename='{table_path}'\n/\n\n&COOLING_PARAMS",
            1,
        )
        continuous_nml = continuous / "run.nml"
        continuous_nml.write_text(namelist_text, encoding="utf-8")
        continuous_result = _run_binary(binary, continuous_nml, continuous)
        (continuous / "run.log").write_text(continuous_result.stdout, encoding="utf-8")
        if continuous_result.returncode != 0:
            raise RuntimeError(
                f"linked HDF5 writer run failed (rc={continuous_result.returncode}):\n"
                + continuous_result.stdout[-12000:]
            )

        outputs = sorted(continuous.glob("output_*/data_*.h5"))
        if len(outputs) != 1:
            raise AssertionError(
                f"expected one bounded HDF5 output, found {outputs}; "
                f"files={[str(path.relative_to(run_root)) for path in run_root.rglob('*') if path.is_file()]}\n"
                + continuous_result.stdout[-16000:]
            )
        output_path = outputs[0]
        with h5py.File(output_path, "r") as handle:
            if "particles" not in handle:
                raise RuntimeError(
                    "linked HDF5 output lacks /particles; groups="
                    + ",".join(sorted(handle.keys()))
                )
            particles = handle["particles"]
            version = int(np.asarray(particles.attrs["stellar_state_schema_version"]).reshape(-1)[0])
            missing = [name for name in RELEASE_FIELDS if name not in particles]
            release_lengths = {name: int(particles[name].shape[0]) for name in RELEASE_FIELDS}
            writer_release_values = {name: particles[name][...].tolist() for name in RELEASE_FIELDS}
            particle_types = np.asarray(particles["ptypep"][...], dtype=np.int32)
            release_nonempty = all(release_lengths[name] > 0 for name in RELEASE_FIELDS)
            if not release_nonempty:
                raise AssertionError("linked HDF5 writer produced empty release datasets")
            writer_release_zero = all(
                np.all(np.asarray(particles[name][...], dtype=np.float64) == 0.0)
                for name in RELEASE_FIELDS
            )
            writer_zero_expected = {
                name: np.zeros(release_lengths[name], dtype=np.float64)
                for name in RELEASE_FIELDS
            }
            writer_zero_match = all(
                np.array_equal(
                    np.asarray(particles[name][...], dtype=np.float64),
                    writer_zero_expected[name],
                )
                for name in RELEASE_FIELDS
            )
            writer_release_values = {
                name: np.asarray(particles[name][...], dtype=np.float64).copy().tolist()
                for name in RELEASE_FIELDS
            }
        # Exercise the same-ncpu ksection checkpoint-tree branch with a real
        # two-rank writer output.  This is separate from the Hilbert fixture
        # below, whose ncpu metadata is intentionally rewritten only for the
        # cross-rank reader contract.
        ksection_initial = run_root / "ks"
        ksection_initial.mkdir()
        shutil.copy2(source_ic_sink, ksection_initial / "ic_sink")
        _write_ascii_particle_ic(ksection_initial / "ic_part")
        ksection_table = ksection_initial / "legacy_compatibility_yields.dat"
        _write_legacy_compatibility_table(ksection_table)
        ksection_text = namelist_text.replace(
            f"yieldtablefilename='{table_path}'",
            f"yieldtablefilename='{ksection_table}'",
        ).replace("pic=.true.\n", "pic=.true.\nordering='ksection'\n", 1)
        ksection_nml = ksection_initial / "run.nml"
        ksection_nml.write_text(ksection_text, encoding="utf-8")
        ksection_initial_result = _run_binary(
            binary, ksection_nml, ksection_initial, nproc=2
        )
        (ksection_initial / "run.log").write_text(
            ksection_initial_result.stdout, encoding="utf-8"
        )
        if ksection_initial_result.returncode != 0:
            raise RuntimeError(
                f"linked ksection writer run failed "
                f"(rc={ksection_initial_result.returncode}):\n"
                + ksection_initial_result.stdout[-12000:]
            )
        ksection_outputs = sorted(ksection_initial.glob("output_*/data_*.h5"))
        if len(ksection_outputs) != 1:
            raise AssertionError(
                f"expected one ksection HDF5 output, found {ksection_outputs}"
            )
        ksection_output = ksection_outputs[0]
        with h5py.File(ksection_output, "r") as handle:
            domain = handle["domain"]
            if "ksec_kmax" not in domain.attrs or "ksec_nbinodes" not in domain.attrs:
                raise AssertionError("ksection writer omitted tree dimension attributes")
            ksection_dimensions = (
                int(np.asarray(domain.attrs["ksec_kmax"]).reshape(-1)[0]),
                int(np.asarray(domain.attrs["ksec_nbinodes"]).reshape(-1)[0]),
            )
            if ksection_dimensions[0] < 2 or ksection_dimensions[1] < 1:
                raise AssertionError(f"invalid ksection writer dimensions {ksection_dimensions}")

        ksection_restart = run_root / "kr"
        ksection_restart.mkdir()
        shutil.copytree(ksection_output.parent, ksection_restart / ksection_output.parent.name)
        ksection_restart_text = ksection_text.replace("nrestart=0", "nrestart=1", 1).replace(
            "tout=0.18", "tout=0.25", 1
        )
        ksection_restart_nml = ksection_restart / "run.nml"
        ksection_restart_nml.write_text(ksection_restart_text, encoding="utf-8")
        ksection_restart_result = _run_binary(
            binary, ksection_restart_nml, ksection_restart, nproc=2
        )
        (ksection_restart / "run.log").write_text(
            ksection_restart_result.stdout, encoding="utf-8"
        )
        if ksection_restart_result.returncode != 0:
            raise RuntimeError(
                f"linked ksection restart failed "
                f"(rc={ksection_restart_result.returncode}):\n"
                + ksection_restart_result.stdout[-12000:]
            )
        if "HDF5: ksection tree restored" not in ksection_restart_result.stdout:
            raise AssertionError("ksection restart did not use the checkpoint tree branch")

        ksection_negative = run_root / "kn"
        ksection_negative.mkdir()
        shutil.copytree(ksection_output.parent, ksection_negative / ksection_output.parent.name)
        ksection_negative_file = ksection_negative / ksection_output.parent.name / ksection_output.name
        with h5py.File(ksection_negative_file, "r+") as handle:
            handle["domain"].attrs["ksec_nbinodes"] = 1000000
        ksection_negative_nml = ksection_negative / "run.nml"
        ksection_negative_nml.write_text(ksection_restart_text, encoding="utf-8")
        ksection_negative_result = _run_binary(
            binary, ksection_negative_nml, ksection_negative, nproc=2
        )
        (ksection_negative / "run.log").write_text(
            ksection_negative_result.stdout, encoding="utf-8"
        )
        if ksection_negative_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted oversized HDF5 ksection dimensions; output:\n"
                + ksection_negative_result.stdout[-12000:]
            )
        if "invalid HDF5 ksection dimensions" not in ksection_negative_result.stdout:
            raise AssertionError(
                "oversized-ksection negative run did not expose dimension diagnostic"
            )
        if version != SCHEMA_VERSION or missing:
            raise AssertionError(
                f"invalid linked HDF5 stellar payload: version={version} missing={missing} "
                f"release_lengths={release_lengths} writer_values={writer_release_values}"
            )

        # Materialize a nonzero PTYPE_STAR state only in this temporary
        # checkpoint.  The linked restart reader restores it into the real
        # particle arrays, and the subsequent linked HDF5 writer must emit the
        # same payload without Python rewriting the writer output.
        restart_seed_types = np.ones(release_lengths["tpp"], dtype=np.int32)
        restart_seed_release = {
            "tpp": np.array([0.125, 0.25, 0.5], dtype=np.float64),
            "mp0": np.array([8.0, 16.0, 32.0], dtype=np.float64),
            "indtab": np.array([1.0, 2.0, 3.0], dtype=np.float64),
        }
        if release_lengths["tpp"] != len(restart_seed_types):
            raise AssertionError("restart seed assumes three active fixture particles")
        with h5py.File(output_path, "r+") as handle:
            particles = handle["particles"]
            particles["ptypep"][...] = restart_seed_types
            for name, values in restart_seed_release.items():
                particles[name][...] = values
        with h5py.File(output_path, "r") as handle:
            restart_seed_types = np.asarray(handle["particles"]["ptypep"][...], dtype=np.int32)
            expected_release = {
                name: np.asarray(handle["particles"][name][...], dtype=np.float64).copy()
                for name in RELEASE_FIELDS
            }
        if not np.all(restart_seed_types == 1):
            raise AssertionError("temporary restart seed did not materialize PTYPE_STAR")
        expected_star_sample = tuple(
            float(expected_release[name][0]) for name in RELEASE_FIELDS
        )
        # The original tiny stellar-HII evolution can finish with no active
        # sinks in its first output.  Materialize one complete, physically
        # bounded sink row in the temporary checkpoint so the linked restart
        # exercises every sink reader and the nindsink consistency guard.
        _materialize_sink_payload(output_path, levelmin=4, nlevelmax=4)
        checkpoint = output_path.parent
        shutil.copytree(checkpoint, restart / checkpoint.name)
        restart_text = namelist_text.replace("nrestart=0", "nrestart=1", 1).replace(
            "tout=0.18", "tout=0.25", 1
        )
        restart_nml = restart / "run.nml"
        restart_nml.write_text(restart_text, encoding="utf-8")
        restart_result = _run_binary(binary, restart_nml, restart)
        (restart / "run.log").write_text(restart_result.stdout, encoding="utf-8")
        if restart_result.returncode != 0:
            raise RuntimeError(
                f"linked HDF5 reader run failed (rc={restart_result.returncode}):\n"
                + restart_result.stdout[-12000:]
            )
        if "HDF5 particle restore done." not in restart_result.stdout:
            raise AssertionError("linked HDF5 reader did not report particle restoration")
        sample_match = re.search(
            r"HDF5 stellar release state sample:\s+"
            r"([+-]?[0-9.]+[Ee][+-][0-9]+)\s+"
            r"([+-]?[0-9.]+[Ee][+-][0-9]+)\s+"
            r"([+-]?[0-9.]+[Ee][+-][0-9]+)",
            restart_result.stdout,
        )
        if sample_match is None:
            raise AssertionError("linked HDF5 reader did not expose a release-state sample")
        restored_sample = tuple(float(value) for value in sample_match.groups())
        expected_sample = expected_star_sample
        if restored_sample != expected_sample:
            raise AssertionError(
                f"linked HDF5 reader restored wrong release-state sample: "
                f"actual={restored_sample} expected={expected_sample}"
            )

        restart_outputs = sorted(
            path
            for path in restart.glob("output_*/data_*.h5")
            if path.parent.name != checkpoint.name
        )
        if len(restart_outputs) != 1:
            raise AssertionError(
                f"expected one post-restart HDF5 writer output, found {restart_outputs};\n"
                + restart_result.stdout[-16000:]
            )
        restart_writer_output = restart_outputs[0]
        with h5py.File(restart_writer_output, "r") as handle:
            restart_writer_particles = handle["particles"]
            restart_writer_types = np.asarray(
                restart_writer_particles["ptypep"][...], dtype=np.int32
            )
            restart_writer_release_values = {
                name: np.asarray(restart_writer_particles[name][...], dtype=np.float64).copy()
                for name in RELEASE_FIELDS
            }
            if "sinks" not in handle:
                raise AssertionError("post-restart HDF5 writer omitted /sinks")
            restart_writer_sinks = handle["sinks"]
            restart_writer_nsink = int(
                np.asarray(restart_writer_sinks.attrs["nsink"]).reshape(-1)[0]
            )
            sink_writer_required = [
                "idsink",
                "msink",
                "xsink_1",
                "xsink_2",
                "xsink_3",
                "vsink_1",
                "vsink_2",
                "vsink_3",
                "tsink",
                "dMsmbh",
                "dMBH_coarse",
                "dMEd_coarse",
                "Esave",
                "jsink_1",
                "jsink_2",
                "jsink_3",
                "bhspin_1",
                "bhspin_2",
                "bhspin_3",
                "spinmag",
                "eps_sink",
            ]
            missing_sink_writer = [
                name for name in sink_writer_required if name not in restart_writer_sinks
            ]
            sink_writer_lengths = {
                name: int(restart_writer_sinks[name].shape[0])
                for name in sink_writer_required
                if name in restart_writer_sinks
            }
            sink_writer_roundtrip = (
                restart_writer_nsink > 0
                and not missing_sink_writer
                and all(
                    length == restart_writer_nsink
                    for length in sink_writer_lengths.values()
                )
            )
            if not sink_writer_roundtrip:
                raise AssertionError(
                    "post-restart HDF5 writer sink payload is incomplete: "
                    f"nsink={restart_writer_nsink} missing={missing_sink_writer} "
                    f"lengths={sink_writer_lengths}"
                )
        restart_writer_nonzero = all(
            np.any(np.abs(values) > 0.0)
            for values in restart_writer_release_values.values()
        )
        restart_writer_payload_match = (
            np.all(restart_writer_types == 1)
            and all(
                np.array_equal(restart_writer_release_values[name], expected_release[name])
                for name in RELEASE_FIELDS
            )
        )
        if not restart_writer_nonzero or not restart_writer_payload_match:
            raise AssertionError(
                "post-restart linked HDF5 writer did not preserve the nonzero "
                f"PTYPE_STAR payload: types={restart_writer_types.tolist()} "
                f"values={ {name: values.tolist() for name, values in restart_writer_release_values.items()} }"
            )

        # The same restored, nonzero PTYPE_STAR checkpoint is also written in
        # native binary format.  Compare that observed stream with the HDF5
        # output using the descriptor emitted by backup_part, so the test does
        # not carry a second implicit record-order contract.
        binary_restart = run_root / "b"
        binary_restart.mkdir()
        shutil.copytree(checkpoint, binary_restart / checkpoint.name)
        binary_restart_nml = binary_restart / "run.nml"
        binary_restart_text = restart_text.replace("outformat='hdf5'", "outformat='binary'", 1)
        binary_restart_nml.write_text(binary_restart_text, encoding="utf-8")
        binary_restart_result = _run_binary(binary, binary_restart_nml, binary_restart)
        (binary_restart / "run.log").write_text(
            binary_restart_result.stdout, encoding="utf-8"
        )
        if binary_restart_result.returncode != 0:
            raise RuntimeError(
                f"linked binary output from HDF5 restart failed "
                f"(rc={binary_restart_result.returncode}):\n"
                + binary_restart_result.stdout[-12000:]
            )
        binary_outputs = sorted(binary_restart.glob("output_*/part_*.out*"))
        if len(binary_outputs) != 1:
            raise AssertionError(
                f"expected one bounded binary particle output, found {binary_outputs}"
            )
        binary_output = binary_outputs[0]
        binary_descriptor = binary_output.parent / "part_file_descriptor.txt"
        if not binary_descriptor.is_file():
            raise AssertionError(f"linked binary writer did not emit {binary_descriptor}")
        binary_records = _read_fortran_records(binary_output)
        binary_release_values, binary_record_order, binary_record_indices = _binary_release_values(
            binary_output, binary_descriptor, binary_records
        )
        binary_value_match = all(
            np.asarray(binary_release_values[name], dtype=np.float64).tobytes()
            == np.asarray(restart_writer_release_values[name], dtype=np.float64).tobytes()
            for name in RELEASE_FIELDS
        )
        binary_nonzero = all(
            np.any(np.abs(np.asarray(binary_release_values[name], dtype=np.float64)) > 0.0)
            for name in RELEASE_FIELDS
        )
        if not binary_nonzero or not binary_value_match:
            raise AssertionError(
                f"binary/HDF5 nonzero release-state mismatch: "
                f"binary={binary_release_values} hdf5={ {name: values.tolist() for name, values in restart_writer_release_values.items()} }"
            )

        cross_ncpu = run_root / "v"
        cross_ncpu.mkdir()
        shutil.copytree(checkpoint, cross_ncpu / checkpoint.name)
        cross_ncpu_nml = cross_ncpu / "run.nml"
        cross_ncpu_nml.write_text(restart_text, encoding="utf-8")
        cross_ncpu_result = _run_binary(
            binary, cross_ncpu_nml, cross_ncpu, nproc=4
        )
        (cross_ncpu / "run.log").write_text(
            cross_ncpu_result.stdout, encoding="utf-8"
        )
        if cross_ncpu_result.returncode != 0:
            raise RuntimeError(
                f"linked HDF5 ncpu-file-to-ncpu=4 reader failed "
                f"(rc={cross_ncpu_result.returncode}):\n"
                + cross_ncpu_result.stdout[-12000:]
            )
        if "HDF5 particle restore done." not in cross_ncpu_result.stdout:
            raise AssertionError("ncpu-file-to-ncpu=4 reader did not restore particles")
        cross_local_count_markers = cross_ncpu_result.stdout.count(
            "HDF5 stellar release local count rank="
        )
        if cross_local_count_markers < 4:
            raise AssertionError(
                "ncpu-file-to-ncpu=4 reader did not report all rank-local counts"
            )
        cross_state_lines = re.findall(
            r"HDF5 stellar release local state rank=\s*(\d+)\s*:\s*(\d+)\s+"
            r"([+-]?[0-9.]+[Ee][+-][0-9]+)\s+"
            r"([+-]?[0-9.]+[Ee][+-][0-9]+)\s+"
            r"([+-]?[0-9.]+[Ee][+-][0-9]+)",
            cross_ncpu_result.stdout,
        )
        cross_empty_ranks = re.findall(
            r"HDF5 stellar release local state rank=\s*(\d+)\s*:\s*0\s+EMPTY",
            cross_ncpu_result.stdout,
        )
        expected_rank_samples = {
            (1, 1): expected_star_sample,
            (2, 1): tuple(float(expected_release[name][1]) for name in RELEASE_FIELDS),
            (3, 1): tuple(float(expected_release[name][2]) for name in RELEASE_FIELDS),
        }
        cross_rank_value_match = True
        for rank_text, count_text, *sample_text in cross_state_lines:
            key = (int(rank_text), int(count_text))
            if key not in expected_rank_samples:
                cross_rank_value_match = False
                break
            cross_rank_value_match = cross_rank_value_match and tuple(
                float(value) for value in sample_text
            ) == expected_rank_samples[key]
        cross_rank_value_match = cross_rank_value_match and len(cross_state_lines) == 3
        cross_zero_rank_match = len(cross_empty_ranks) == 1
        if not cross_rank_value_match or not cross_zero_rank_match:
            raise AssertionError(
                f"cross-ncpu per-rank release state mismatch: states={cross_state_lines} "
                f"empty={cross_empty_ranks}"
            )

        same_ncpu = run_root / "s"
        same_ncpu.mkdir()
        shutil.copytree(checkpoint, same_ncpu / checkpoint.name)
        same_ncpu_file = same_ncpu / checkpoint.name / output_path.name
        _rewrite_checkpoint_for_same_ncpu(same_ncpu_file, ncpu=2)
        same_ncpu_nml = same_ncpu / "run.nml"
        same_ncpu_nml.write_text(restart_text, encoding="utf-8")
        same_ncpu_result = _run_binary(
            binary, same_ncpu_nml, same_ncpu, nproc=2
        )
        (same_ncpu / "run.log").write_text(
            same_ncpu_result.stdout, encoding="utf-8"
        )
        if same_ncpu_result.returncode != 0:
            raise RuntimeError(
                f"linked same-ncpu=2 HDF5 reader failed "
                f"(rc={same_ncpu_result.returncode}):\n"
                + same_ncpu_result.stdout[-12000:]
            )
        same_ncpu_state_lines = re.findall(
            r"HDF5 stellar release local state rank=\s*(\d+)\s*:\s*(\d+)\s+"
            r"([+-]?[0-9.]+[Ee][+-][0-9]+)\s+"
            r"([+-]?[0-9.]+[Ee][+-][0-9]+)\s+"
            r"([+-]?[0-9.]+[Ee][+-][0-9]+)",
            same_ncpu_result.stdout,
        )
        same_ncpu_expected = {
            (1, 2): tuple(float(expected_release[name][0]) for name in RELEASE_FIELDS),
            (2, 1): tuple(float(expected_release[name][2]) for name in RELEASE_FIELDS),
        }
        same_ncpu_value_match = all(
            (int(rank), int(count)) in same_ncpu_expected
            and tuple(float(value) for value in sample)
            == same_ncpu_expected[(int(rank), int(count))]
            for rank, count, *sample in same_ncpu_state_lines
        ) and len(same_ncpu_state_lines) == 2
        if (
            "HDF5 particle restore done." not in same_ncpu_result.stdout
            or not same_ncpu_value_match
        ):
            raise AssertionError(
                f"same-ncpu=2 restore mismatch: states={same_ncpu_state_lines}\n"
                + same_ncpu_result.stdout[-12000:]
            )

        ngrid_dataset_name = _first_dataset_named(output_path, "ngrid_per_cpu")
        negative_ngrid = run_root / "gn"
        negative_ngrid.mkdir()
        shutil.copytree(checkpoint, negative_ngrid / checkpoint.name)
        negative_ngrid_file = negative_ngrid / checkpoint.name / output_path.name
        with h5py.File(negative_ngrid_file, "r+") as handle:
            del handle[ngrid_dataset_name]
            handle.create_dataset(ngrid_dataset_name, data=np.array([-1], dtype=np.int32))
        negative_ngrid_nml = negative_ngrid / "run.nml"
        negative_ngrid_nml.write_text(restart_text, encoding="utf-8")
        negative_ngrid_result = _run_binary(
            binary, negative_ngrid_nml, negative_ngrid, nproc=2
        )
        (negative_ngrid / "run.log").write_text(
            negative_ngrid_result.stdout, encoding="utf-8"
        )
        if negative_ngrid_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted negative ngrid_per_cpu entry; output:\n"
                + negative_ngrid_result.stdout[-12000:]
            )
        if "invalid ngrid_per_cpu: negative entry" not in negative_ngrid_result.stdout:
            raise AssertionError(
                "negative-ngrid_per_cpu run did not expose its entry diagnostic"
            )

        wrong_length_ngrid = run_root / "gl"
        wrong_length_ngrid.mkdir()
        shutil.copytree(checkpoint, wrong_length_ngrid / checkpoint.name)
        wrong_length_ngrid_file = wrong_length_ngrid / checkpoint.name / output_path.name
        with h5py.File(wrong_length_ngrid_file, "r+") as handle:
            values = np.asarray(handle[ngrid_dataset_name][...], dtype=np.int32)
            del handle[ngrid_dataset_name]
            handle.create_dataset(
                ngrid_dataset_name,
                data=np.concatenate([values, np.array([0], dtype=np.int32)]),
            )
        wrong_length_ngrid_nml = wrong_length_ngrid / "run.nml"
        wrong_length_ngrid_nml.write_text(restart_text, encoding="utf-8")
        wrong_length_ngrid_result = _run_binary(
            binary, wrong_length_ngrid_nml, wrong_length_ngrid, nproc=2
        )
        (wrong_length_ngrid / "run.log").write_text(
            wrong_length_ngrid_result.stdout, encoding="utf-8"
        )
        if wrong_length_ngrid_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted wrong-length ngrid_per_cpu dataset; output:\n"
                + wrong_length_ngrid_result.stdout[-12000:]
            )
        if "failed checked HDF5 read for ngrid_per_cpu" not in wrong_length_ngrid_result.stdout:
            raise AssertionError(
                "wrong-length ngrid_per_cpu run did not expose its extent diagnostic"
            )

        son_flag_dataset_name = _first_dataset_named(output_path, "son_flag")
        negative_amr_payload = run_root / "ap"
        negative_amr_payload.mkdir()
        shutil.copytree(checkpoint, negative_amr_payload / checkpoint.name)
        negative_amr_payload_file = (
            negative_amr_payload / checkpoint.name / output_path.name
        )
        with h5py.File(negative_amr_payload_file, "r+") as handle:
            values = np.asarray(handle[son_flag_dataset_name][...], dtype=np.int32)
            if values.size < 2:
                raise AssertionError(
                    f"fixture {son_flag_dataset_name} is too small for an extent negative"
                )
            del handle[son_flag_dataset_name]
            handle.create_dataset(son_flag_dataset_name, data=values[:-1])
        negative_amr_payload_nml = negative_amr_payload / "run.nml"
        negative_amr_payload_nml.write_text(restart_text, encoding="utf-8")
        negative_amr_payload_result = _run_binary(
            binary, negative_amr_payload_nml, negative_amr_payload, nproc=4
        )
        (negative_amr_payload / "run.log").write_text(
            negative_amr_payload_result.stdout, encoding="utf-8"
        )
        if negative_amr_payload_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted truncated AMR son_flag payload; output:\n"
                + negative_amr_payload_result.stdout[-12000:]
            )
        if "checked AMR son_flag read failed" not in negative_amr_payload_result.stdout:
            raise AssertionError(
                "truncated-AMR son_flag negative run did not expose its extent diagnostic"
            )

        negative_nsink = run_root / "sk"
        negative_nsink.mkdir()
        shutil.copytree(checkpoint, negative_nsink / checkpoint.name)
        negative_nsink_file = negative_nsink / checkpoint.name / output_path.name
        with h5py.File(negative_nsink_file, "r+") as handle:
            if "sinks" not in handle:
                raise AssertionError("fixture lacks /sinks group for nsink guard")
            handle["sinks"].attrs["nsink"] = 1000000
        negative_nsink_nml = negative_nsink / "run.nml"
        negative_nsink_nml.write_text(restart_text, encoding="utf-8")
        negative_nsink_result = _run_binary(
            binary, negative_nsink_nml, negative_nsink, nproc=2
        )
        (negative_nsink / "run.log").write_text(
            negative_nsink_result.stdout, encoding="utf-8"
        )
        if negative_nsink_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted nsink beyond nsinkmax; output:\n"
                + negative_nsink_result.stdout[-12000:]
            )
        if "invalid HDF5 nsink=" not in negative_nsink_result.stdout:
            raise AssertionError(
                "oversized-nsink negative run did not expose its bound diagnostic"
            )

        negative_nindsink = run_root / "si"
        negative_nindsink.mkdir()
        shutil.copytree(checkpoint, negative_nindsink / checkpoint.name)
        negative_nindsink_file = negative_nindsink / checkpoint.name / output_path.name
        with h5py.File(negative_nindsink_file, "r+") as handle:
            sinks = handle["sinks"]
            if int(np.asarray(sinks.attrs["nsink"]).reshape(-1)[0]) > 0:
                sinks.attrs["nindsink"] = 0
            else:
                raise AssertionError(
                    "fixture has no active sinks; nindsink consistency negative is not executable"
                )
        negative_nindsink_nml = negative_nindsink / "run.nml"
        negative_nindsink_nml.write_text(restart_text, encoding="utf-8")
        negative_nindsink_result = _run_binary(
            binary, negative_nindsink_nml, negative_nindsink, nproc=2
        )
        (negative_nindsink / "run.log").write_text(
            negative_nindsink_result.stdout, encoding="utf-8"
        )
        if negative_nindsink_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted nindsink below the idsink maximum; output:\n"
                + negative_nindsink_result.stdout[-12000:]
            )
        if "nindsink is below idsink maximum" not in negative_nindsink_result.stdout:
            raise AssertionError(
                "inconsistent-nindsink negative run did not expose its consistency diagnostic"
            )

        negative_stellar_ledger = run_root / "sl"
        negative_stellar_ledger.mkdir()
        shutil.copytree(checkpoint, negative_stellar_ledger / checkpoint.name)
        negative_stellar_ledger_file = (
            negative_stellar_ledger / checkpoint.name / output_path.name
        )
        with h5py.File(negative_stellar_ledger_file, "r+") as handle:
            del handle["particles"].attrs["nstar_tot"]
        negative_stellar_ledger_nml = negative_stellar_ledger / "run.nml"
        negative_stellar_ledger_nml.write_text(restart_text, encoding="utf-8")
        negative_stellar_ledger_result = _run_binary(
            binary, negative_stellar_ledger_nml, negative_stellar_ledger, nproc=2
        )
        (negative_stellar_ledger / "run.log").write_text(
            negative_stellar_ledger_result.stdout, encoding="utf-8"
        )
        if negative_stellar_ledger_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted HDF5 restart without nstar_tot; output:\n"
                + negative_stellar_ledger_result.stdout[-12000:]
            )
        if "failed checked HDF5 read for particles/nstar_tot" not in negative_stellar_ledger_result.stdout:
            raise AssertionError(
                "missing-nstar_tot negative run did not expose its ledger diagnostic"
            )

        negative_header = run_root / "ha"
        negative_header.mkdir()
        shutil.copytree(checkpoint, negative_header / checkpoint.name)
        negative_header_file = negative_header / checkpoint.name / output_path.name
        with h5py.File(negative_header_file, "r+") as handle:
            del handle["header"].attrs["aexp"]
        negative_header_nml = negative_header / "run.nml"
        negative_header_nml.write_text(restart_text, encoding="utf-8")
        negative_header_result = _run_binary(
            binary, negative_header_nml, negative_header, nproc=2
        )
        (negative_header / "run.log").write_text(
            negative_header_result.stdout, encoding="utf-8"
        )
        if negative_header_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted HDF5 restart without header/aexp; output:\n"
                + negative_header_result.stdout[-12000:]
            )
        if "failed checked HDF5 read for header/aexp" not in negative_header_result.stdout:
            raise AssertionError(
                "missing-header/aexp negative run did not expose its clock diagnostic"
            )

        negative_npart_negative = run_root / "nneg"
        negative_npart_negative.mkdir()
        shutil.copytree(checkpoint, negative_npart_negative / checkpoint.name)
        negative_npart_negative_file = (
            negative_npart_negative / checkpoint.name / output_path.name
        )
        with h5py.File(negative_npart_negative_file, "r+") as handle:
            particles = handle["particles"]
            del particles["npart_per_cpu"]
            particles.create_dataset("npart_per_cpu", data=np.array([-1], dtype=np.int32))
        negative_npart_negative_nml = negative_npart_negative / "run.nml"
        negative_npart_negative_nml.write_text(restart_text, encoding="utf-8")
        negative_npart_negative_result = _run_binary(
            binary, negative_npart_negative_nml, negative_npart_negative, nproc=2
        )
        (negative_npart_negative / "run.log").write_text(
            negative_npart_negative_result.stdout, encoding="utf-8"
        )
        if negative_npart_negative_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted negative npart_per_cpu entry; output:\n"
                + negative_npart_negative_result.stdout[-12000:]
            )
        if "invalid npart_per_cpu: negative entry" not in negative_npart_negative_result.stdout:
            raise AssertionError(
                "negative-npart_per_cpu run did not expose its entry diagnostic"
            )

        negative_npart_length = run_root / "nlen"
        negative_npart_length.mkdir()
        shutil.copytree(checkpoint, negative_npart_length / checkpoint.name)
        negative_npart_length_file = negative_npart_length / checkpoint.name / output_path.name
        with h5py.File(negative_npart_length_file, "r+") as handle:
            particles = handle["particles"]
            del particles["npart_per_cpu"]
            particles.create_dataset(
                "npart_per_cpu", data=np.array([3, 0], dtype=np.int32)
            )
        negative_npart_length_nml = negative_npart_length / "run.nml"
        negative_npart_length_nml.write_text(restart_text, encoding="utf-8")
        negative_npart_length_result = _run_binary(
            binary, negative_npart_length_nml, negative_npart_length, nproc=2
        )
        (negative_npart_length / "run.log").write_text(
            negative_npart_length_result.stdout, encoding="utf-8"
        )
        if negative_npart_length_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted wrong-length npart_per_cpu dataset; output:\n"
                + negative_npart_length_result.stdout[-12000:]
            )
        if "failed checked HDF5 read for npart_per_cpu" not in negative_npart_length_result.stdout:
            raise AssertionError(
                "wrong-length npart_per_cpu run did not expose its extent diagnostic"
            )

        negative_npart = run_root / "nn"
        negative_npart.mkdir()
        shutil.copytree(checkpoint, negative_npart / checkpoint.name)
        negative_npart_file = negative_npart / checkpoint.name / output_path.name
        with h5py.File(negative_npart_file, "r+") as handle:
            del handle["particles"]["npart_per_cpu"]
        negative_npart_nml = negative_npart / "run.nml"
        negative_npart_nml.write_text(restart_text, encoding="utf-8")
        negative_npart_result = _run_binary(
            binary, negative_npart_nml, negative_npart, nproc=2
        )
        (negative_npart / "run.log").write_text(
            negative_npart_result.stdout, encoding="utf-8"
        )
        if negative_npart_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted HDF5 restart without npart_per_cpu; output:\n"
                + negative_npart_result.stdout[-12000:]
            )
        if "failed checked HDF5 read for npart_per_cpu" not in negative_npart_result.stdout:
            raise AssertionError(
                "missing-npart_per_cpu negative run did not expose its specific diagnostic"
            )

        negative_count = run_root / "nc"
        negative_count.mkdir()
        shutil.copytree(checkpoint, negative_count / checkpoint.name)
        negative_count_file = negative_count / checkpoint.name / output_path.name
        with h5py.File(negative_count_file, "r+") as handle:
            particles = handle["particles"]
            del particles["npart_per_cpu"]
            particles.create_dataset("npart_per_cpu", data=np.array([2], dtype=np.int32))
        negative_count_nml = negative_count / "run.nml"
        negative_count_nml.write_text(restart_text, encoding="utf-8")
        negative_count_result = _run_binary(
            binary, negative_count_nml, negative_count, nproc=2
        )
        (negative_count / "run.log").write_text(
            negative_count_result.stdout, encoding="utf-8"
        )
        if negative_count_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted HDF5 restart with inconsistent npart_per_cpu sum; output:\n"
                + negative_count_result.stdout[-12000:]
            )
        if "invalid npart_per_cpu: sum=" not in negative_count_result.stdout:
            raise AssertionError(
                "inconsistent-npart_per_cpu negative run did not expose its sum diagnostic"
            )

        negative_schema = run_root / "ns"
        negative_schema.mkdir()
        shutil.copytree(checkpoint, negative_schema / checkpoint.name)
        negative_schema_file = negative_schema / checkpoint.name / output_path.name
        with h5py.File(negative_schema_file, "r+") as handle:
            del handle["particles"].attrs["stellar_state_schema_version"]
        negative_schema_nml = negative_schema / "run.nml"
        negative_schema_nml.write_text(restart_text, encoding="utf-8")
        negative_schema_result = _run_binary(
            binary, negative_schema_nml, negative_schema
        )
        (negative_schema / "run.log").write_text(
            negative_schema_result.stdout, encoding="utf-8"
        )
        if negative_schema_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted HDF5 restart without schema marker; output:\n"
                + negative_schema_result.stdout[-12000:]
            )
        if "stellar_state_schema_version" not in negative_schema_result.stdout:
            raise AssertionError(
                "missing-schema negative run did not expose the schema-specific diagnostic"
            )

        negative_schema_extent = run_root / "nse"
        negative_schema_extent.mkdir()
        shutil.copytree(checkpoint, negative_schema_extent / checkpoint.name)
        negative_schema_extent_file = (
            negative_schema_extent / checkpoint.name / output_path.name
        )
        with h5py.File(negative_schema_extent_file, "r+") as handle:
            handle["particles"].attrs["stellar_state_schema_version"] = np.array(
                [SCHEMA_VERSION, SCHEMA_VERSION], dtype=np.int32
            )
        negative_schema_extent_nml = negative_schema_extent / "run.nml"
        negative_schema_extent_nml.write_text(restart_text, encoding="utf-8")
        negative_schema_extent_result = _run_binary(
            binary, negative_schema_extent_nml, negative_schema_extent, nproc=2
        )
        (negative_schema_extent / "run.log").write_text(
            negative_schema_extent_result.stdout, encoding="utf-8"
        )
        if negative_schema_extent_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted non-scalar stellar schema attribute; output:\n"
                + negative_schema_extent_result.stdout[-12000:]
            )
        if "failed checked HDF5 read for particles/stellar_state_schema_version" not in negative_schema_extent_result.stdout:
            raise AssertionError(
                "non-scalar schema negative run did not expose its extent diagnostic"
            )

        negative_extent = run_root / "ne"
        negative_extent.mkdir()
        shutil.copytree(checkpoint, negative_extent / checkpoint.name)
        negative_extent_file = negative_extent / checkpoint.name / output_path.name
        with h5py.File(negative_extent_file, "r+") as handle:
            particles = handle["particles"]
            del particles["indtab"]
            particles.create_dataset("indtab", data=np.array([0.0], dtype=np.float64))
        negative_extent_nml = negative_extent / "run.nml"
        negative_extent_nml.write_text(restart_text, encoding="utf-8")
        negative_extent_result = _run_binary(
            binary, negative_extent_nml, negative_extent
        )
        (negative_extent / "run.log").write_text(
            negative_extent_result.stdout, encoding="utf-8"
        )
        if negative_extent_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted HDF5 release dataset with bad extent; output:\n"
                + negative_extent_result.stdout[-12000:]
            )
        if "failed checked HDF5 read for indtab" not in negative_extent_result.stdout:
            raise AssertionError(
                "bad-extent negative run did not expose the indtab-specific diagnostic"
            )

        negative_ptype = run_root / "np"
        negative_ptype.mkdir()
        shutil.copytree(checkpoint, negative_ptype / checkpoint.name)
        negative_ptype_file = negative_ptype / checkpoint.name / output_path.name
        with h5py.File(negative_ptype_file, "r+") as handle:
            particles = handle["particles"]
            del particles["ptypep"]
            particles.create_dataset("ptypep", data=np.array([1], dtype=np.int32))
        negative_ptype_nml = negative_ptype / "run.nml"
        negative_ptype_nml.write_text(restart_text, encoding="utf-8")
        negative_ptype_result = _run_binary(binary, negative_ptype_nml, negative_ptype)
        (negative_ptype / "run.log").write_text(
            negative_ptype_result.stdout, encoding="utf-8"
        )
        if negative_ptype_result.returncode == 0:
            raise AssertionError(
                "Fortran accepted HDF5 restart with truncated ptypep; output:\n"
                + negative_ptype_result.stdout[-12000:]
            )
        if "failed checked HDF5 read for ptypep" not in negative_ptype_result.stdout:
            raise AssertionError(
                "truncated-ptypep negative run did not expose the ptypep-specific diagnostic"
            )

    return {
        "writer_output": "linked HDF5 production binary",
        "reader_output": "linked HDF5 production binary",
        "schema_version": version,
        "active_particle_count": release_lengths["tpp"],
        "release_dataset_lengths": release_lengths,
        "writer_release_values": writer_release_values,
        "writer_particle_type_counts": {
            "PTYPE_DM": int(np.count_nonzero(particle_types == 0)),
            "PTYPE_STAR": int(np.count_nonzero(particle_types == 1)),
            "PTYPE_SINK": int(np.count_nonzero(particle_types == 2)),
        },
        "writer_release_state_zero": writer_release_zero,
        "writer_release_zero_match": writer_zero_match,
        "restart_seed_particle_type": "PTYPE_STAR",
        "restart_seed_release_values": {
            name: values.tolist() for name, values in restart_seed_release.items()
        },
        "restart_writer_nonzero_payload": {
            name: values.tolist() for name, values in restart_writer_release_values.items()
        },
        "restart_writer_nonzero": restart_writer_nonzero,
        "restart_writer_nonzero_payload_match": restart_writer_payload_match,
        "binary_release_values": binary_release_values,
        "binary_release_record_indices": binary_record_indices,
        "binary_nonzero_payload": binary_nonzero,
        "binary_hdf5_writer_bitwise_match": binary_value_match,
        "release_state_value_match": restart_writer_payload_match,
        "binary_release_record_order": binary_record_order,
        "restored_release_state_sample": list(restored_sample),
        "restored_release_state_value_match": restored_sample == expected_sample,
        "restart_particle_restore_marker": "HDF5 particle restore done." in restart_result.stdout,
        "cross_ncpu_reader_nproc": 4,
        "cross_ncpu_particle_restore_marker": "HDF5 particle restore done." in cross_ncpu_result.stdout,
        "cross_ncpu_local_count_markers": cross_local_count_markers,
        "cross_ncpu_rank_value_match": cross_rank_value_match,
        "cross_ncpu_zero_particle_rank_covered": cross_zero_rank_match,
        "same_ncpu_reader_nproc": 2,
        "same_ncpu_rank_value_match": same_ncpu_value_match,
        "linked_sink_payload_exercised": (
            "HDF5 particle restore done." in restart_result.stdout
            and sink_writer_roundtrip
        ),
        "linked_sink_writer_nsink": restart_writer_nsink,
        "linked_sink_writer_roundtrip": sink_writer_roundtrip,
        "fortran_missing_schema_rejected": (
            negative_schema_result.returncode != 0
            and "stellar_state_schema_version" in negative_schema_result.stdout
        ),
        "fortran_non_scalar_schema_attribute_rejected": (
            negative_schema_extent_result.returncode != 0
            and "failed checked HDF5 read for particles/stellar_state_schema_version"
            in negative_schema_extent_result.stdout
        ),
        "fortran_bad_extent_rejected": (
            negative_extent_result.returncode != 0
            and "failed checked HDF5 read for indtab" in negative_extent_result.stdout
        ),
        "fortran_truncated_ptypep_rejected": (
            negative_ptype_result.returncode != 0
            and "failed checked HDF5 read for ptypep" in negative_ptype_result.stdout
        ),
        "fortran_missing_npart_per_cpu_rejected": (
            negative_npart_result.returncode != 0
            and "failed checked HDF5 read for npart_per_cpu" in negative_npart_result.stdout
        ),
        "fortran_inconsistent_npart_per_cpu_rejected": (
            negative_count_result.returncode != 0
            and "invalid npart_per_cpu: sum=" in negative_count_result.stdout
        ),
        "fortran_negative_npart_per_cpu_rejected": (
            negative_npart_negative_result.returncode != 0
            and "invalid npart_per_cpu: negative entry" in negative_npart_negative_result.stdout
        ),
        "fortran_wrong_length_npart_per_cpu_rejected": (
            negative_npart_length_result.returncode != 0
            and "failed checked HDF5 read for npart_per_cpu" in negative_npart_length_result.stdout
        ),
        "fortran_negative_ngrid_per_cpu_rejected": (
            negative_ngrid_result.returncode != 0
            and "invalid ngrid_per_cpu: negative entry" in negative_ngrid_result.stdout
        ),
        "fortran_wrong_length_ngrid_per_cpu_rejected": (
            wrong_length_ngrid_result.returncode != 0
            and "failed checked HDF5 read for ngrid_per_cpu" in wrong_length_ngrid_result.stdout
        ),
        "fortran_truncated_amr_son_flag_rejected": (
            negative_amr_payload_result.returncode != 0
            and "checked AMR son_flag read failed" in negative_amr_payload_result.stdout
        ),
        "fortran_oversized_nsink_rejected": (
            negative_nsink_result.returncode != 0
            and "invalid HDF5 nsink=" in negative_nsink_result.stdout
        ),
        "fortran_inconsistent_nindsink_rejected": (
            negative_nindsink_result.returncode != 0
            and "nindsink is below idsink maximum" in negative_nindsink_result.stdout
        ),
        "fortran_missing_stellar_ledger_attribute_rejected": (
            negative_stellar_ledger_result.returncode != 0
            and "failed checked HDF5 read for particles/nstar_tot"
            in negative_stellar_ledger_result.stdout
        ),
        "fortran_missing_header_aexp_rejected": (
            negative_header_result.returncode != 0
            and "failed checked HDF5 read for header/aexp" in negative_header_result.stdout
        ),
        "ksection_runtime_writer_dimensions": list(ksection_dimensions),
        "ksection_runtime_restart_marker": (
            "HDF5: ksection tree restored" in ksection_restart_result.stdout
        ),
        "ksection_oversized_dimensions_rejected": (
            ksection_negative_result.returncode != 0
            and "invalid HDF5 ksection dimensions" in ksection_negative_result.stdout
        ),
        "same_ncpu_metadata_injected": True,
        "injected_restart_payload": True,
        "true_ptype_star_continuation_equivalence": False,
        "binary_build": _binary_provenance(binary),
    }


def _chimes_element_stoichiometry(proto_header: Path) -> tuple[list[str], np.ndarray]:
    """Read the network ordering and stoichiometry used by this build."""
    header_text = proto_header.read_text(encoding="utf-8")
    enum_match = re.search(
        r"Enumeration of the indices for.*?enum\s*\{(.*?)\};",
        header_text,
        flags=re.DOTALL,
    )
    if enum_match is None:
        raise AssertionError(f"cannot locate CHIMES species enum in {proto_header}")
    names: list[str | None] = [None] * 157
    for match in re.finditer(
        r"^\s*(sp_[A-Za-z0-9_]+)\s*,?\s*/\*\s*(\d+)\s*\*/",
        enum_match.group(1),
        flags=re.MULTILINE,
    ):
        name, index = match.group(1), int(match.group(2))
        if not 0 <= index < len(names) or names[index] is not None:
            raise AssertionError(f"invalid/duplicate CHIMES species index {index}: {name}")
        names[index] = name
    if any(name is None for name in names):
        raise AssertionError("CHIMES enum does not define all 157 species indices")
    species_names = [str(name) for name in names]
    species_index = {name: index for index, name in enumerate(species_names)}
    if species_index.get("sp_HeIII") != 6 or species_index.get("sp_CH") != 145:
        raise AssertionError("CHIMES species ordering does not match the HDF5 field anchors")

    bridge_text = (ROOT / "patch/lagRamses/snrt_chimes_bridge.c").read_text(encoding="utf-8")

    def initializer(name: str, count: int) -> list[str]:
        match = re.search(
            rf"\b(?:static\s+)?const\s+int\s+{re.escape(name)}\[{count}\]\s*=\s*\{{([^}}]+)\}}\s*;",
            bridge_text,
        )
        if match is None:
            raise AssertionError(f"cannot locate CHIMES stoichiometry array {name}[{count}]")
        values = [value.strip() for value in match.group(1).split(",")]
        if len(values) != count:
            raise AssertionError(f"wrong length for CHIMES stoichiometry array {name}")
        return values

    neutral = initializer("neutral", 11)
    atomic_z = [int(value) for value in initializer("atomic_z", 11)]
    matrix = np.zeros((157, 11), dtype=np.float64)
    for element, (neutral_name, maximum_charge) in enumerate(zip(neutral, atomic_z, strict=True)):
        if neutral_name not in species_index:
            raise AssertionError(f"CHIMES neutral species missing from enum: {neutral_name}")
        start = species_index[neutral_name]
        for charge_state in range(maximum_charge + 1):
            slot = start + charge_state
            if slot >= len(species_names):
                raise AssertionError(f"atomic species block exceeds CHIMES network: {neutral_name}")
            matrix[slot, element] = 1.0

    negative_ions = re.findall(
        r"nuclei\[(sp_[A-Za-z0-9_]+)\]\[(\d+)\]\s*=\s*1\s*;",
        bridge_text,
    )
    expected_negative_ions = {"sp_Hm": 0, "sp_Cm": 2, "sp_Om": 4}
    parsed_negative_ions = {name: int(element) for name, element in negative_ions}
    if parsed_negative_ions != expected_negative_ions:
        raise AssertionError(f"unexpected CHIMES negative-ion stoichiometry: {parsed_negative_ions}")
    for name, element in parsed_negative_ions.items():
        matrix[species_index[name], element] = 1.0

    molecular_start = species_index.get("sp_H2")
    if molecular_start is None:
        raise AssertionError("CHIMES network lacks sp_H2")
    molecule_h = [int(value) for value in initializer("mol_h", 20)]
    molecule_c = [int(value) for value in initializer("mol_c", 20)]
    molecule_o = [int(value) for value in initializer("mol_o", 20)]
    for molecule in range(20):
        slot = molecular_start + molecule
        if slot >= len(species_names):
            raise AssertionError("CHIMES molecular block exceeds the 157-species network")
        matrix[slot, 0] = molecule_h[molecule]
        matrix[slot, 2] = molecule_c[molecule]
        matrix[slot, 4] = molecule_o[molecule]
    zero_rows = np.flatnonzero(np.sum(np.abs(matrix), axis=1) == 0.0)
    if zero_rows.tolist() != [species_index["sp_elec"]]:
        raise AssertionError(f"unexpected element-free CHIMES species: {zero_rows.tolist()}")
    return species_names, matrix


def _restart_cell_element_budgets(
    left: h5py.File,
    right: h5py.File,
    grid_permutations: dict[str, np.ndarray],
    grid_coordinates: dict[str, np.ndarray],
    outlier_cells: dict[tuple[str, int, int], dict[str, object]],
    proto_header: Path,
) -> list[dict[str, object]]:
    """Compute elemental state at comparator outlier cells from all saved species."""
    if not outlier_cells:
        return []
    species_names, stoichiometry = _chimes_element_stoichiometry(proto_header)
    element_names = ["H", "He", "C", "N", "O", "Ne", "Mg", "Si", "S", "Ca", "Fe"]
    reports: list[dict[str, object]] = []
    for (level, grid_row, cell_in_grid), metadata in sorted(outlier_cells.items()):
        permutation = grid_permutations[level]
        continuous = np.empty(157, dtype=np.float64)
        restarted = np.empty(157, dtype=np.float64)
        for species_index in range(157):
            dataset = f"hydro/{level}/uold_{species_index + CHIMES_HDF5_SPECIES_OFFSET}"
            if dataset not in left or dataset not in right:
                raise AssertionError(f"missing CHIMES species field needed for elemental budget: {dataset}")
            x = np.asarray(left[dataset]).reshape(len(permutation), 8, -1)
            y = np.asarray(right[dataset]).reshape(len(permutation), 8, -1)[permutation]
            if x.shape[2] != 1 or y.shape[2] != 1:
                raise AssertionError(f"expected one scalar per cell for CHIMES species field {dataset}")
            continuous[species_index] = x[grid_row, cell_in_grid, 0]
            restarted[species_index] = y[grid_row, cell_in_grid, 0]
        element_left = stoichiometry.T @ continuous
        element_right = stoichiometry.T @ restarted
        element_report: dict[str, object] = {}
        for index, element in enumerate(element_names):
            delta = float(element_left[index] - element_right[index])
            scale = max(abs(float(element_left[index])), abs(float(element_right[index])))
            relative = abs(delta) / scale if scale > 0.0 else (0.0 if delta == 0.0 else None)
            element_report[element] = {
                "continuous": float(element_left[index]),
                "restarted": float(element_right[index]),
                "signed_continuous_minus_restarted": delta,
                "relative_to_larger_inventory": relative,
            }
        outlier_species = []
        for value in metadata["outlier_species"]:
            entry = dict(value)
            slot = int(entry.pop("species_index"))
            entry["species"] = species_names[slot]
            outlier_species.append(entry)
        grid_center = [float(value) for value in grid_coordinates[level][grid_row]]
        reports.append({
            "level": level,
            "continuous_grid_row": grid_row,
            "cell_in_grid": cell_in_grid,
            "grid_center_xyz": grid_center,
            "outlier_species": outlier_species,
            "element_state_basis": "CHIMES nuclear sums from saved species state, in RAMSES hydro-state units",
            "elemental_state": element_report,
        })
    return reports


def compare_m5_coupled(
    left: Path,
    right: Path,
    checkpoint: Path | None,
    expected_step: int = 4,
    candidate_profile_id: str | None = None,
    require_stellar_return: bool = True,
    relative_tolerance: float = 1e-12,
    chimes_proto_header: Path | None = None,
    *,
    expected_checkpoint_step: int = 2,
    expect_gravity: bool = True,
) -> dict[str, object]:
    """Compare actual coupled outputs, not synthetic reader/schema fixtures.

    Same-rank/static-layout comparison only. The default relative tolerance is
    1e-12 with absolute tolerance 1e-25; a restricted candidate restart may
    supply a candidate-specific relative tolerance. For M5 spherical-harmonic coefficients,
    the relative scale is the largest of that coefficient and its channel's
    l=0 coefficient in either run; applying only a component-relative scale
    to a high-l coefficient near zero would compare it against its own
    numerical noise instead of the represented radiation.
    Integer, source identity and contract attributes must match exactly.
    """
    if not np.isfinite(relative_tolerance) or not (0.0 < relative_tolerance <= 1e-6):
        raise ValueError("restart relative tolerance must be finite and in (0, 1e-6]")
    if (relative_tolerance != 1e-12
            and candidate_profile_id != "snrt_agn25_joint_diag_20261102_v1"):
        raise ValueError("non-default restart tolerance is restricted to the AGN25 diagnostic profile")
    if checkpoint is not None and not 0 < expected_checkpoint_step < expected_step:
        raise ValueError("checkpoint step must precede the final step")
    rtol, atol = relative_tolerance, 1e-25
    scopes = ("hydro/", "snrt/", "particles/") + (("gravity/",) if expect_gravity else ())
    paths = (left, right) if checkpoint is None else (left, right, checkpoint)
    candidate_identity: dict[str, str] = {}
    if candidate_profile_id is not None:
        manifest_path = ROOT / "simulation" / "snrt" / "data" / (
            f"{candidate_profile_id}_diagnostic_asset_manifest_v1.json"
        )
        source_path = ROOT / "simulation" / "snrt" / "data" / (
            f"{candidate_profile_id}_source_boundary_contract_v1.json"
        )
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        source_contract = json.loads(source_path.read_text(encoding="utf-8"))
        identity = source_contract["runtime_contract_identity"]
        if (manifest.get("group_profile", {}).get("id") != candidate_profile_id
                or manifest.get("group_profile", {}).get("runtime_admissible") is not False
                or source_contract.get("profile_id") != candidate_profile_id
                or source_contract.get("group_set_id") != candidate_profile_id):
            raise AssertionError("candidate restart comparison inputs are not bound to the restricted profile")
        candidate_identity = {
            "group_set_id": candidate_profile_id,
            "source_sha256": str(identity["source_sha256"]),
            "source_commit": str(identity["source_commit_binding"]),
            "approval": str(identity["approval_id"]),
            "edges_sha256": str(source_contract["group_edges_sha256"]),
            "spectral_status": str(identity["contract_status"]),
            "fraction_semantics": str(identity["fraction_semantics"]),
            "chimes_bank_sha256": str(manifest["components"]["chimes"]["atomic_sha256"]),
            "chimes_molecular_sha256": str(manifest["components"]["chimes"]["molecular_sha256"]),
        }

        def text_attr(value: object) -> str:
            if isinstance(value, np.ndarray):
                if value.size != 1:
                    return str(value).rstrip("\x00 ")
                value = value.flat[0]
            if isinstance(value, np.generic):
                value = value.item()
            if isinstance(value, bytes):
                return value.decode("ascii").rstrip("\x00 ")
            return str(value).rstrip("\x00 ")

        for path in paths:
            with h5py.File(path, "r") as handle:
                attrs = handle["snrt"].attrs
                for key, expected in candidate_identity.items():
                    if key not in attrs or text_attr(attrs[key]) != expected:
                        raise AssertionError(
                            f"candidate checkpoint identity mismatch in {path}: {key}"
                        )
        primary_groups = int(manifest["group_profile"]["group_count"])
    else:
        primary_groups = M5_PRIMARY_GROUPS
    for path in paths:
        assert path.is_file() and (path.parent / "COMPLETE").is_file(), path
        with h5py.File(path, "r") as handle:
            assert ("gravity" in handle) == expect_gravity, (path, "gravity output", expect_gravity)
    if checkpoint is not None:
        with h5py.File(checkpoint, "r") as seed:
            expected_ncpu = int(np.asarray(seed["header"].attrs["ncpu"]).flat[0])
            assert expected_ncpu >= 1
            checkpoint_step = int(np.asarray(seed["header"].attrs["nstep_coarse"]).flat[0])
            assert checkpoint_step == expected_checkpoint_step, (checkpoint_step, expected_checkpoint_step)
            assert int(np.asarray(seed["snrt"].attrs["moment_order"]).flat[0]) == 5
            assert int(np.asarray(seed["snrt"].attrs["format_version"]).flat[0]) >= 1000
            width = int(np.asarray(seed["snrt"].attrs["cell_width"]).flat[0])
            # This executable's level0 angular family pads M5 coefficients
            # into 80 entries/group. Signed higher moments are NOT photon counts.
            payload = np.asarray(seed["snrt/level_2"]).reshape(64, width)
            minimum_width = M5_PAYLOAD_HEADER + 2 * M5_STORAGE_STRIDE * primary_groups
            assert width >= minimum_width and np.all(np.isfinite(payload))
            photon_columns = slice(
                M5_PAYLOAD_HEADER,
                M5_PAYLOAD_HEADER + M5_STORAGE_STRIDE * primary_groups,
                M5_STORAGE_STRIDE,
            )
            assert np.any(payload[:, photon_columns] > 0), "checkpoint has no live primary photons"
            existing_stars = set(np.asarray(seed["particles/identity"])[
                np.asarray(seed["particles/ptypep"]) == 1])
    else:
        with h5py.File(left, "r") as seed:
            expected_ncpu = int(np.asarray(seed["header"].attrs["ncpu"]).flat[0])
            assert expected_ncpu >= 1
            assert int(np.asarray(seed["snrt"].attrs["moment_order"]).flat[0]) == 5
            assert int(np.asarray(seed["snrt"].attrs["format_version"]).flat[0]) >= 1000
        existing_stars = set()
    with h5py.File(left, "r") as a, h5py.File(right, "r") as b:
        nsink_a = (
            int(np.asarray(a["sinks"].attrs["nsink"]).reshape(-1)[0])
            if "sinks" in a else 0
        )
        nsink_b = (
            int(np.asarray(b["sinks"].attrs["nsink"]).reshape(-1)[0])
            if "sinks" in b else 0
        )
        assert nsink_a == nsink_b, ("nsink", nsink_a, nsink_b)
        if nsink_a > 0:
            scopes = (*scopes, "sinks/")

        def ordering_name(handle: h5py.File) -> str:
            value = handle["header"].attrs["ordering"]
            if isinstance(value, np.ndarray):
                value = value.flat[0]
            if isinstance(value, bytes):
                value = value.decode("ascii")
            return str(value).rstrip("\x00 ").lower()

        ordering_a = ordering_name(a)
        ordering_b = ordering_name(b)
        assert ordering_a == ordering_b, ("ordering", ordering_a, ordering_b)
        # Multi-rank Hilbert HDF5 restarts intentionally rebuild their
        # decomposition, even when ncpu is unchanged. Preserve exact owner
        # equality for fixed-decomposition comparisons.
        allow_owner_redistribution = (
            checkpoint is not None and expected_ncpu > 1 and ordering_a == "hilbert"
        )
        snrt_attrs = a["snrt"].attrs
        transport_model = np.asarray(snrt_attrs["transport_model"]).flat[0]
        if isinstance(transport_model, bytes):
            transport_model = transport_model.decode("ascii")
        assert transport_model == "compact_mn_mc15_v1"
        moment_order = int(np.asarray(snrt_attrs["moment_order"]).flat[0])
        moment_count = (moment_order + 1) ** 2
        m5_payload_width = int(np.asarray(snrt_attrs["cell_width"]).flat[0])
        ir_width = m5_payload_width - M5_PAYLOAD_HEADER - 2 * M5_STORAGE_STRIDE * primary_groups
        assert ir_width >= 0 and ir_width % M5_STORAGE_STRIDE == 0
        ir_groups = ir_width // M5_STORAGE_STRIDE
        assert moment_count <= M5_STORAGE_STRIDE
        m5_layout = {
            "moment_order": moment_order,
            "moment_count": moment_count,
            "primary_groups": primary_groups,
            "storage_stride": M5_STORAGE_STRIDE,
            "ir_groups": ir_groups,
            "payload_width": m5_payload_width,
        }
        for handle in (a, b):
            assert int(np.asarray(handle["header"].attrs["ncpu"]).flat[0]) == expected_ncpu
            assert int(np.asarray(handle["header"].attrs["nstep_coarse"]).flat[0]) == expected_step
            assert int(np.asarray(handle["snrt"].attrs["moment_order"]).flat[0]) == 5
            assert int(np.asarray(handle["snrt"].attrs["format_version"]).flat[0]) >= 1000
            stars = np.asarray(handle["particles/ptypep"]) == 1
            mass = np.asarray(handle["particles/mass"])[stars]
            initial = np.asarray(handle["particles/mp0"])[stars]
            if require_stellar_return:
                assert np.any(stars) and np.all(mass > 0) and np.all(initial >= mass)
            if checkpoint is not None and require_stellar_return:
                assert np.sum(initial - mass) > 0, "ordinary stellar return was not exercised"
        def objects(handle: h5py.File, kind: type) -> list[str]:
            names: list[str] = []
            handle.visititems(lambda name, obj: names.append(name)
                              if isinstance(obj, kind) and name.startswith(scopes) else None)
            return sorted(names)
        # Distributed restart/remap can change both rank-local grid-list order
        # and grid ownership. Compare physical state at the SAME coordinate,
        # never file row number. Ownership is checked for valid rank IDs and
        # reported, but is not physical state: the HDF5 Hilbert restart path
        # deliberately rebuilds its domain decomposition.
        grid_permutations = {}
        grid_coordinates = {}
        owner_map_differences = {}
        grid_owner_differences = {}
        grid_counts_by_rank = {}
        levels_a = sorted(a["amr"].keys())
        levels_b = sorted(b["amr"].keys())
        assert levels_a == levels_b, ("amr_levels", levels_a, levels_b)
        for level in levels_a:
            xyz_a = np.column_stack([a[f"amr/{level}/xg_{i}"][:] for i in (1, 2, 3)])
            xyz_b = np.column_stack([b[f"amr/{level}/xg_{i}"][:] for i in (1, 2, 3)])
            rows_b = {tuple(row): i for i, row in enumerate(xyz_b)}
            assert len(rows_b) == len(xyz_b) == len(xyz_a)
            assert len({tuple(row) for row in xyz_a}) == len(xyz_a)
            assert set(rows_b) == {tuple(row) for row in xyz_a}, level
            permutation = np.array([rows_b[tuple(row)] for row in xyz_a])
            grid_permutations[level] = permutation
            grid_coordinates[level] = xyz_a
            son_a = np.asarray(a[f"amr/{level}/son_flag"]).reshape(-1, 8)
            son_b = np.asarray(b[f"amr/{level}/son_flag"]).reshape(-1, 8)[permutation]
            assert np.array_equal(son_a, son_b), (level, "son_flag")
            owner_a = np.asarray(a[f"amr/{level}/cpu_map"]).reshape(-1, 8)
            owner_b = np.asarray(b[f"amr/{level}/cpu_map"]).reshape(-1, 8)[permutation]
            for label, owners in (("continuous", owner_a), ("restarted", owner_b)):
                valid = (owners >= 1) & (owners <= expected_ncpu)
                assert np.all(valid), (
                    level, "invalid_cpu_map", label,
                    np.unique(owners[~valid]).tolist(), expected_ncpu,
                )
            owner_map_differences[level] = int(np.count_nonzero(owner_a != owner_b))
            counts_a = np.asarray(a[f"amr/{level}/ngrid_per_cpu"], dtype=np.int64).reshape(-1)
            counts_b = np.asarray(b[f"amr/{level}/ngrid_per_cpu"], dtype=np.int64).reshape(-1)
            for label, counts, xyz in (("continuous", counts_a, xyz_a),
                                       ("restarted", counts_b, xyz_b)):
                assert counts.size == expected_ncpu and np.all(counts >= 0), (
                    level, "invalid_ngrid_per_cpu", label, counts.tolist(), expected_ncpu,
                )
                assert int(counts.sum()) == len(xyz), (
                    level, "ngrid_per_cpu_coverage", label, int(counts.sum()), len(xyz),
                )
            grid_counts_by_rank[level] = {
                "continuous": counts_a.tolist(),
                "restarted": counts_b.tolist(),
            }
            grid_cpu_a = np.repeat(np.arange(1, expected_ncpu + 1), counts_a)
            grid_cpu_b = np.repeat(np.arange(1, expected_ncpu + 1), counts_b)[permutation]
            grid_owner_differences[level] = int(np.count_nonzero(grid_cpu_a != grid_cpu_b))
            if not allow_owner_redistribution:
                assert np.array_equal(owner_a, owner_b), (level, "cpu_map")
                assert np.array_equal(counts_a, counts_b), (level, "ngrid_per_cpu")
        same_row_identity = all(
            np.array_equal(a[f"particles/{key}"], b[f"particles/{key}"])
            for key in ("identity", "ptypep", "levelp")
        )
        ids_a = np.asarray(a["particles/identity"])
        kinds_a = np.asarray(a["particles/ptypep"])
        levels_a = np.asarray(a["particles/levelp"])
        # Equal arrays of repeated sentinel IDs do not establish row identity:
        # RAMSES can reorder indistinguishable-ID particles on HDF5 restart.
        same_row_identity = same_row_identity and len({
            (int(kind), int(ident), int(level))
            for ident, kind, level in zip(ids_a, kinds_a, levels_a, strict=True)
        }) == len(ids_a)

        def particle_keys(handle: h5py.File) -> list[tuple]:
            p = handle["particles"]
            ids, kinds, levels = (np.asarray(p[k]) for k in ("identity", "ptypep", "levelp"))
            birth = np.asarray(p["birth_epoch"])
            xyz = np.column_stack([p[f"x_{i}"][:] for i in (1, 2, 3)])
            keys = []
            sentinel_occurrences: dict[tuple, int] = {}
            for i, ident in enumerate(ids):
                if kinds[i] == 1 and ident in existing_stars:
                    key = (1, 0, int(ident))
                elif kinds[i] == 1:
                    # NEW stars receive sequential rank/list-order labels.
                    # Match their exact birth event, not a newly assigned ID.
                    key = (1, 1, float(birth[i]), *xyz[i])
                elif same_row_identity:
                    key = (int(kinds[i]), 0, int(ident), int(levels[i]), i)
                elif int(ident) < 0:
                    # Repeated sentinel IDs have no stable particle key. Match
                    # by periodic physical position rounded well below the
                    # comparator tolerance; retain a per-position multiplicity
                    # for truly coincident particles, whose remaining fields
                    # are then checked after the deterministic pairing.
                    pos = tuple(round(float(value) % 1.0, 12) for value in xyz[i])
                    base = (int(kinds[i]), 0, int(ident), int(levels[i]), *pos)
                    ordinal = sentinel_occurrences.get(base, 0)
                    sentinel_occurrences[base] = ordinal + 1
                    key = (*base, ordinal)
                else:
                    key = (int(kinds[i]), 0, int(ident), int(levels[i]), *xyz[i])
                keys.append(key)
            assert len(set(keys)) == len(keys), "ambiguous particle birth/identity match"
            return keys
        keys_a, keys_b = particle_keys(a), particle_keys(b)
        if set(keys_a) == set(keys_b):
            rows_b = {key: i for i, key in enumerate(keys_b)}
            particle_permutation = np.array([rows_b[key] for key in keys_a])
            particle_match_method = "exact_physical_event_keys"
        else:
            # The same-rank CPU/GPU pair can differ by roundoff in birth time
            # and position. If the complete particle ID/type/level arrays are
            # still identical row by row, align those rows and let the normal
            # numerical tolerance report the physical-state differences.
            # This does not accept a changed inventory or relax any tolerance.
            assert same_row_identity, "particle event/identity inventory differs"
            particle_permutation = np.arange(len(keys_a))
            particle_match_method = "exact_row_identity_type_level"
        ids_a = np.asarray(a["particles/identity"])
        ids_b = np.asarray(b["particles/identity"])[particle_permutation]
        relabelled = ids_a != ids_b
        for i in np.flatnonzero(relabelled):
            assert keys_a[i][:2] == (1, 1), "pre-existing/nonstellar ID changed"
        assert np.array_equal(np.sort(ids_a), np.sort(ids_b)), "ID inventory changed"
        particle_counts_a = np.asarray(a["particles/npart_per_cpu"], dtype=np.int64).reshape(-1)
        particle_counts_b = np.asarray(b["particles/npart_per_cpu"], dtype=np.int64).reshape(-1)
        for label, counts, particles in (("continuous", particle_counts_a, ids_a),
                                         ("restarted", particle_counts_b, ids_b)):
            assert counts.size == expected_ncpu and np.all(counts >= 0), (
                "invalid_npart_per_cpu", label, counts.tolist(), expected_ncpu,
            )
            assert int(counts.sum()) == len(particles), (
                "npart_per_cpu_coverage", label, int(counts.sum()), len(particles),
            )
        if not allow_owner_redistribution:
            assert np.array_equal(particle_counts_a, particle_counts_b), "npart_per_cpu"
        names = objects(a, h5py.Dataset)
        assert names == objects(b, h5py.Dataset) and names
        assert all(any(name.startswith(scope) for name in names) for scope in scopes)
        differences = []
        tolerance_violations = []
        repartition_metadata_datasets = set()
        chemistry_outlier_cells: dict[tuple[str, int, int], dict[str, object]] = {}
        for name in names:
            x, y = np.asarray(a[name]), np.asarray(b[name])
            assert x.shape == y.shape and x.dtype == y.dtype, name
            if allow_owner_redistribution and name == "particles/npart_per_cpu":
                repartition_metadata_datasets.add(name)
                continue
            level = name.split("/")[1]
            if level in grid_permutations:
                permutation = grid_permutations[level]
                x = x.reshape(len(permutation), 8, -1)
                y = y.reshape(len(permutation), 8, -1)[permutation]
            elif name.startswith("particles/") and x.size == len(particle_permutation):
                y = y[particle_permutation]
            if name == "particles/identity" and np.any(relabelled):
                continue  # Checked exact old IDs and new-label bijection above.
            if x.dtype.kind in "fiuc":
                assert np.all(np.isfinite(x)) and np.all(np.isfinite(y)), name
            if not np.array_equal(x, y):
                assert x.dtype.kind == "f", name
                delta = np.abs(x-y)
                limit = atol + rtol*np.abs(y)
                if name.startswith("snrt/level_") and len(x.shape) == 3:
                    # Primary photon and endpoint-weight M5 arrays are group
                    # major (direction stride within each group). The live IR
                    # serializer stores groups contiguously within each moment.
                    for base in (M5_PAYLOAD_HEADER,
                                 M5_PAYLOAD_HEADER + M5_STORAGE_STRIDE * primary_groups):
                        for group in range(primary_groups):
                            first = base + group * M5_STORAGE_STRIDE
                            scale = np.maximum(np.abs(x[:, :, first]), np.abs(y[:, :, first]))
                            target = limit[:, :, first:first + moment_count]
                            target[...] = atol + rtol * np.maximum(
                                np.maximum(
                                    np.abs(x[:, :, first:first + moment_count]),
                                    np.abs(y[:, :, first:first + moment_count]),
                                ),
                                scale[:, :, None],
                            )
                    if ir_groups:
                        base = (M5_PAYLOAD_HEADER
                                + 2 * M5_STORAGE_STRIDE * primary_groups)
                        for group in range(ir_groups):
                            indices = base + group + np.arange(M5_STORAGE_STRIDE) * ir_groups
                            first = int(indices[0])
                            scale = np.maximum(np.abs(x[:, :, first]), np.abs(y[:, :, first]))
                            active = indices[:moment_count]
                            limit[:, :, active] = atol + rtol * np.maximum(
                                np.maximum(np.abs(x[:, :, active]), np.abs(y[:, :, active])),
                                scale[:, :, None],
                            )
                outside = delta > limit
                outside_count = int(np.count_nonzero(outside))
                ratio = delta / limit
                max_index = (
                    tuple(int(i) for i in np.unravel_index(int(np.argmax(ratio)), ratio.shape))
                    if ratio.size else ()
                )
                max_location: dict[str, object] = {"array_index": list(max_index)}
                if level in grid_permutations and len(max_index) == 3:
                    grid_row, cell_in_grid, component = max_index
                    max_location.update({
                        "level": level,
                        "left_grid_row": grid_row,
                        "right_grid_row": int(grid_permutations[level][grid_row]),
                        "cell_in_grid": cell_in_grid,
                        "component_in_dataset": component,
                        "grid_center_xyz": [
                            float(value) for value in grid_coordinates[level][grid_row]
                        ],
                    })
                if max_index:
                    summary_left = float(x[max_index])
                    summary_right = float(y[max_index])
                    summary_signed = summary_left - summary_right
                else:
                    summary_left = summary_right = summary_signed = 0.0
                summary = {
                    "name": name,
                    "max_absolute": float(np.max(delta)) if delta.size else 0.0,
                    "max_tolerance_ratio": float(np.max(ratio)) if ratio.size else 0.0,
                    "elements_outside_tolerance": outside_count,
                    "max_tolerance_location": max_location,
                    "left_value_at_max_tolerance_location": summary_left,
                    "right_value_at_max_tolerance_location": summary_right,
                    "signed_left_minus_right_at_max_tolerance_location": summary_signed,
                }
                uold_match = re.fullmatch(r"hydro/(level_\d+)/uold_(\d+)", name)
                if outside_count and uold_match is not None:
                    species_index = int(uold_match.group(2)) - CHIMES_HDF5_SPECIES_OFFSET
                    if 0 <= species_index < 157:
                        for sample in np.argwhere(outside):
                            if len(sample) != 3:
                                raise AssertionError(f"unexpected CHIMES field shape for {name}: {x.shape}")
                            grid_row, cell_in_grid, component = (int(i) for i in sample)
                            key = (uold_match.group(1), grid_row, cell_in_grid)
                            cell = chemistry_outlier_cells.setdefault(
                                key, {"outlier_species": []}
                            )
                            cell["outlier_species"].append({
                                "species_index": species_index,
                                "dataset": name,
                                "component": component,
                                "continuous_value": float(x[grid_row, cell_in_grid, component]),
                                "restarted_value": float(y[grid_row, cell_in_grid, component]),
                                "signed_continuous_minus_restarted": float(
                                    x[grid_row, cell_in_grid, component]
                                    - y[grid_row, cell_in_grid, component]
                                ),
                                "tolerance_ratio": float(ratio[grid_row, cell_in_grid, component]),
                            })
                differences.append(summary)
                if outside_count:
                    tolerance_violations.append(summary)
        groups = objects(a, h5py.Group)
        assert groups == objects(b, h5py.Group)
        attribute_count = 0
        for name in (*[scope[:-1] for scope in scopes], *groups):
            assert set(a[name].attrs) == set(b[name].attrs), name
            for key in a[name].attrs:
                assert np.array_equal(a[name].attrs[key], b[name].attrs[key]), (name, key)
                attribute_count += 1
        clocks = {}
        clock_tolerance_violations = []
        clock_keys = ("time", "aexp", "dtnew", "dtold", "nstep", "nstep_coarse")
        if any("proper_time" in h["header"].attrs for h in (a, b)):
            clock_keys += ("proper_time",)
        for key in clock_keys:
            x, y = a["header"].attrs[key], b["header"].attrs[key]
            clocks[key] = bool(np.array_equal(x, y))
            delta = np.abs(np.asarray(x) - np.asarray(y))
            limit = 1e-12 * np.abs(np.asarray(y))
            ratio = np.divide(
                delta, limit, out=np.full(np.broadcast_shapes(delta.shape, limit.shape), np.inf),
                where=limit > 0,
            )
            ratio = np.where((delta == 0) & (limit == 0), 0.0, ratio)
            outside = delta > limit
            if np.any(outside):
                clock_tolerance_violations.append({
                    "name": key,
                    "max_absolute": float(np.max(delta)),
                    "elements_outside_tolerance": int(np.count_nonzero(outside)),
                    "max_tolerance_ratio": float(np.max(ratio)),
                })
        if candidate_profile_id is not None:
            comparison_label = "M5_AGN25_CANDIDATE_RESTART"
        else:
            comparison_label = (
                "M5_COUPLED_RESTART" if checkpoint is not None else "M5_COUPLED_FINAL_PAIR"
            )
        if tolerance_violations and clock_tolerance_violations:
            status = f"{comparison_label}_FAIL_CLOCK_AND_NUMERIC_TOLERANCE"
        elif clock_tolerance_violations:
            status = f"{comparison_label}_FAIL_CLOCK_TOLERANCE"
        elif tolerance_violations:
            status = f"{comparison_label}_FAIL_NUMERIC_TOLERANCE"
        else:
            status = f"{comparison_label}_PASS"
        violations_by_scope: dict[str, dict[str, int | float]] = {}
        for violation in tolerance_violations:
            scope = str(violation["name"]).split("/", 1)[0]
            summary = violations_by_scope.setdefault(
                scope, {"datasets": 0, "elements_outside_tolerance": 0,
                        "max_tolerance_ratio": 0.0}
            )
            summary["datasets"] += 1
            summary["elements_outside_tolerance"] += int(
                violation["elements_outside_tolerance"]
            )
            summary["max_tolerance_ratio"] = max(
                float(summary["max_tolerance_ratio"]),
                float(violation["max_tolerance_ratio"]),
            )
        chemistry_element_budgets: list[dict[str, object]] = []
        chemistry_diagnostic_sources: dict[str, str | int] = {}
        if candidate_profile_id is not None:
            if chimes_proto_header is None:
                raise ValueError("candidate restart diagnostics require the matching CHIMES proto header")
            stoichiometry_source = ROOT / "patch/lagRamses/snrt_chimes_bridge.c"
            chemistry_diagnostic_sources = {
                "species_header": str(chimes_proto_header),
                "species_header_sha256": hashlib.sha256(chimes_proto_header.read_bytes()).hexdigest(),
                "stoichiometry_source": str(stoichiometry_source),
                "stoichiometry_source_sha256": hashlib.sha256(stoichiometry_source.read_bytes()).hexdigest(),
                "hdf5_uold_offset_from_zero_based_species_index": CHIMES_HDF5_SPECIES_OFFSET,
            }
            chemistry_element_budgets = _restart_cell_element_budgets(
                a, b, grid_permutations, grid_coordinates,
                chemistry_outlier_cells, chimes_proto_header,
            )
        return {"status": status, "comparison_mode": comparison_label,
                "expected_step": expected_step, "moment_order": 5,
                "compared_datasets": len(names)-len(repartition_metadata_datasets),
                "bitwise_datasets": (len(names)-len(repartition_metadata_datasets)
                                     -len(differences)-int(np.any(relabelled))),
                "floating_differences": differences, "exact_contract_attributes": attribute_count,
                "chemistry_element_budgets_at_outlier_cells": chemistry_element_budgets,
                "chemistry_diagnostic_sources": chemistry_diagnostic_sources,
                "tolerance_violations": tolerance_violations,
                "tolerance_violations_by_scope": violations_by_scope,
                "clock_tolerance_violations": clock_tolerance_violations,
                "clock_bitwise": clocks, "rtol": rtol, "atol": atol,
                "tolerance_basis": ("restricted_candidate_restart_override"
                                    if candidate_profile_id is not None else
                                    "legacy_default_restart_tolerance"),
                "grid_identity": (
                    "exact_level_xyz_and_son;valid_cpu_owner_with_remap_count"
                    if allow_owner_redistribution else
                    "exact_level_xyz_and_son_and_cpu_owner"
                ),
                "ordering": ordering_a,
                "owner_redistribution_allowed": allow_owner_redistribution,
                "cpu_map_mismatch_cells_by_level": owner_map_differences,
                "cpu_map_mismatch_cells_total": sum(owner_map_differences.values()),
                "grid_owner_mismatch_grids_by_level": grid_owner_differences,
                "grid_counts_by_rank_by_level": grid_counts_by_rank,
                "particle_counts_by_rank": {
                    "continuous": particle_counts_a.tolist(),
                    "restarted": particle_counts_b.tolist(),
                },
                "repartition_metadata_datasets": sorted(repartition_metadata_datasets),
                "reordered_grids": {level: int(np.count_nonzero(p != np.arange(len(p))))
                                    for level, p in grid_permutations.items()},
                "particle_identity": particle_match_method,
                "new_star_ID_relabellings": int(np.count_nonzero(relabelled)),
                "snrt_moment_tolerance": {
                    "scale": "max_pair_component_or_same_channel_l0",
                    "atol": atol,
                    "rtol": rtol,
                    **m5_layout,
                },
                "mpi_ranks": expected_ncpu,
                "scope": (f"same_MPI{expected_ncpu}_restricted_{candidate_profile_id}_cold_dust_chimes"
                          if candidate_profile_id is not None else
                          f"same_MPI{expected_ncpu}_effective_population_co_moving_dust")}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--fortran-runtime",
        action="store_true",
        help="also run the bounded one-rank linked HDF5 writer/reader fixture",
    )
    parser.add_argument("--compare-m5-coupled", nargs=2, type=Path, metavar=("CONTINUOUS", "RESTARTED"))
    parser.add_argument("--compare-m5-candidate-restart", nargs=2, type=Path,
                        metavar=("CONTINUOUS", "RESTARTED"))
    parser.add_argument("--candidate-restart-rtol", type=float, default=1e-12,
                        help="relative tolerance for candidate-only restart comparison (atol remains 1e-25)")
    parser.add_argument("--compare-m5-coupled-pair", nargs=2, type=Path, metavar=("LEFT", "RIGHT"))
    parser.add_argument("--expected-step", type=int)
    parser.add_argument("--without-gravity", action="store_true",
                        help="assert that --compare-m5-coupled outputs have no gravity group")
    parser.add_argument("--expected-checkpoint-step", type=int,
                        help="expected donor coarse step for --compare-m5-coupled (default 2)")
    parser.add_argument("--source-checkpoint", type=Path)
    parser.add_argument("--chimes-proto-header", type=Path,
                        help="matching CHIMES enum header for candidate chemistry diagnostics")
    args = parser.parse_args()
    if (args.compare_m5_candidate_restart is None
            and args.candidate_restart_rtol != 1e-12):
        parser.error("--candidate-restart-rtol is only valid with --compare-m5-candidate-restart")
    if args.without_gravity and args.compare_m5_coupled is None:
        parser.error("--without-gravity needs --compare-m5-coupled")
    if args.expected_checkpoint_step is not None and args.compare_m5_coupled is None:
        parser.error("--expected-checkpoint-step needs --compare-m5-coupled")
    if args.compare_m5_candidate_restart is not None:
        if (args.source_checkpoint is None or args.chimes_proto_header is None
                or args.fortran_runtime or args.expected_step is not None
                or args.compare_m5_coupled is not None
                or args.compare_m5_coupled_pair is not None):
            parser.error("candidate restart comparison needs --source-checkpoint, --chimes-proto-header, and no other comparison mode")
        result = compare_m5_coupled(
            *args.compare_m5_candidate_restart, args.source_checkpoint,
            candidate_profile_id="snrt_agn25_joint_diag_20261102_v1",
            require_stellar_return=False,
            relative_tolerance=args.candidate_restart_rtol,
            chimes_proto_header=args.chimes_proto_header,
        )
        print(json.dumps(result, indent=2), flush=True)
        if result["status"] != "M5_AGN25_CANDIDATE_RESTART_PASS":
            raise SystemExit(1)
        return
    if args.compare_m5_coupled is not None:
        if (args.source_checkpoint is None or args.fortran_runtime
                or args.compare_m5_coupled_pair is not None):
            parser.error("coupled comparison needs --source-checkpoint and cannot run synthetic fixtures")
        final_step = 4 if args.expected_step is None else args.expected_step
        donor_step = 2 if args.expected_checkpoint_step is None else args.expected_checkpoint_step
        if not 0 < donor_step < final_step:
            parser.error("expected checkpoint step must be positive and precede the expected final step")
        result = compare_m5_coupled(
            *args.compare_m5_coupled, args.source_checkpoint,
            expected_step=final_step, expected_checkpoint_step=donor_step,
            expect_gravity=not args.without_gravity,
        )
        print(json.dumps(result, indent=2), flush=True)
        if result["status"] != "M5_COUPLED_RESTART_PASS":
            raise SystemExit(1)
        return
    if args.compare_m5_coupled_pair is not None:
        if (args.source_checkpoint is not None or args.fortran_runtime
                or args.expected_step is None or args.expected_step < 1):
            parser.error("coupled final-pair comparison needs --expected-step and no checkpoint/fixtures")
        result = compare_m5_coupled(
            *args.compare_m5_coupled_pair, None, expected_step=args.expected_step
        )
        print(json.dumps(result, indent=2), flush=True)
        if result["status"] != "M5_COUPLED_FINAL_PAIR_PASS":
            raise SystemExit(1)
        return
    if args.expected_step is not None:
        parser.error("--expected-step needs --compare-m5-coupled or --compare-m5-coupled-pair")
    if args.source_checkpoint is not None:
        parser.error("--source-checkpoint needs --compare-m5-coupled")

    backup_text = BACKUP.read_text(encoding="utf-8")
    restore_text = RESTORE.read_text(encoding="utf-8")
    source_checks = {
        "backup_schema_marker": "stellar_state_schema_version" in backup_text,
        "backup_tpp": "'tpp'" in backup_text,
        "backup_mp0": "'mp0'" in backup_text,
        "backup_indtab": "'indtab'" in backup_text,
        "restore_schema_guard": "h5aexists_f" in restore_text
        and "unsupported HDF5 stellar state schema" in restore_text,
        "restore_checked_schema_attribute": "hdf5_read_attr_int_checked" in restore_text
        and "stellar_state_schema_version" in restore_text
        and "failed checked HDF5 read for particles/stellar_state_schema_version" in restore_text,
        "restore_tpp": "hdf5_read_dataset_1d_dp_checked(grp_id, 'tpp'" in restore_text,
        "restore_checked_release_reads": "hdf5_read_dataset_1d_dp_checked" in restore_text
        and all(f"'{name}'" in restore_text for name in RELEASE_FIELDS),
        "restore_checked_particle_reads": all(
            name in restore_text
            for name in (
                "hdf5_read_dataset_1d_dp_checked(grp_id, 'x_",
                "hdf5_read_dataset_1d_dp_checked(grp_id, 'v_",
                "hdf5_read_dataset_1d_dp_checked(grp_id, 'mass'",
                "hdf5_read_dataset_1d_int8_checked(grp_id, 'identity'",
                "hdf5_read_dataset_1d_int_checked(grp_id, 'levelp'",
                "hdf5_read_dataset_1d_int_checked(grp_id, 'ptypep'",
            )
        ),
        "restore_checked_npart_per_cpu": "hdf5_read_dataset_all_int_checked" in restore_text
        and "failed checked HDF5 read for npart_per_cpu" in restore_text
        and "invalid npart_per_cpu: sum=" in restore_text
        and "invalid npart_per_cpu: negative entry" in restore_text,
        "restore_checked_ngrid_per_cpu": "failed checked HDF5 read for ngrid_per_cpu" in restore_text
        and "invalid ngrid_per_cpu: negative entry" in restore_text,
        "restore_checked_sink_count": "invalid HDF5 nsink=" in restore_text
        and "nindsink is below idsink maximum" in restore_text
        and "nsink > nsinkmax" in restore_text,
        "restore_checked_sink_payload": "hdf5_restore_sink_dp_checked" in restore_text
        and "hdf5_restore_sink_int_checked" in restore_text
        and "failed checked HDF5 read for sink dataset" in restore_text,
        "restore_checked_adm_payload": "dark_energy_int" in restore_text
        and "dark_h2_frac" in restore_text
        and "hdf5_read_dataset_1d_dp_checked" in restore_text,
        "restore_checked_stellar_ledger": "hdf5_read_attr_int8_checked" in restore_text
        and "hdf5_read_attr_dp_checked" in restore_text
        and "failed checked HDF5 read for particles/nstar_tot" in restore_text
        and "failed checked HDF5 read for particles/mstar_tot" in restore_text
        and "failed checked HDF5 read for particles/mstar_lost" in restore_text,
        "restore_checked_header_clock": "hdf5_restore_header_dp_checked" in restore_text
        and "hdf5_restore_header_int_checked" in restore_text
        and "hdf5_restore_header_dp_array_checked" in restore_text
        and "hdf5_restore_header_string_checked" in restore_text
        and "hdf5_restore_header_dp_checked(grp_id, 'aexp', aexp)" in restore_text,
        "restore_checked_amr_payload": "hdf5_read_dataset_collective_dp_checked" in restore_text
        and "hdf5_read_dataset_collective_int_checked" in restore_text
        and "checked AMR son_flag read failed" in restore_text
        and "hdf5_read_dataset_all_int_checked" in restore_text,
        "restore_checked_ksection": "hdf5_read_dataset_all_dp_checked" in restore_text
        and "invalid HDF5 ksection dimensions" in restore_text
        and "failed checked HDF5 read for ksec_wall" in restore_text,
        "restore_restart_abort": "hdf5_restart_abort" in restore_text,
        "restore_local_count_diagnostic": "HDF5 stellar release local count rank=" in restore_text,
    }
    if not all(source_checks.values()):
        raise AssertionError(f"incomplete production HDF5 source contract: {source_checks}")

    build_root = ROOT / "build"
    build_root.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="p0_hdf5_stellar_restart_", dir=build_root) as temporary_directory:
        root = Path(temporary_directory)
        valid = root / "valid.h5"
        legacy = root / "legacy_missing_release_state.h5"
        _write_synthetic_checkpoint(valid, include_release_state=True)
        _write_synthetic_checkpoint(legacy, include_release_state=False)
        valid_state = _read_and_validate(valid)
        expected_state = {
            name: _synthetic_arrays()[name].tobytes() for name in RELEASE_FIELDS
        }
        if valid_state != expected_state:
            raise AssertionError("synthetic HDF5 state was not bitwise preserved")
        try:
            _read_and_validate(legacy)
        except RuntimeError as error:
            legacy_rejected = "missing stellar release fields" in str(error)
        else:
            legacy_rejected = False
        if not legacy_rejected:
            raise AssertionError("legacy/incomplete HDF5 state was not rejected")

    evidence = {
        "schema": "lagramses-hdf5-stellar-restart-state",
        "schema_version": SCHEMA_VERSION,
        "release_fields": list(RELEASE_FIELDS),
        "bitwise_synthetic_roundtrip": valid_state == expected_state,
        "legacy_missing_state_rejected": legacy_rejected,
        "production_fortran_source_guard": all(source_checks.values()),
        "production_fortran_runtime_roundtrip": False,
        "scope": "bounded synthetic schema contract; no RAMSES output opened",
    }
    if args.fortran_runtime:
        evidence["production_fortran_runtime_roundtrip"] = _run_fortran_hdf5_roundtrip(ROOT)
        evidence["scope"] = (
            "bounded one-rank HDF5/binary writer plus one-rank and four-rank "
            "HDF5 reader fixtures, two-rank same-ncpu and negative fixtures; "
            "post-restart writer uses a temporary "
            "PTYPE_STAR seed; no production data used; fixture runtime outputs "
            "were opened"
        )
    if not evidence["bitwise_synthetic_roundtrip"]:
        raise AssertionError("unexpected synthetic payload size")
    # The default synthetic check is intentionally non-mutating.  Only the
    # explicit linked-runtime run may update durable provenance, preventing a
    # quick smoke test from overwriting a passing runtime artifact.
    if args.fortran_runtime:
        EVIDENCE.write_text(json.dumps(evidence, indent=2) + "\n", encoding="utf-8")
    runtime_status = bool(args.fortran_runtime)
    print(
        "P0_HDF5_STELLAR_RESTART_CONTRACT_OK "
        f"bitwise_synthetic=True legacy_fail_closed=True "
        f"fortran_runtime_roundtrip={str(runtime_status).lower()}"
    )


if __name__ == "__main__":
    main()
