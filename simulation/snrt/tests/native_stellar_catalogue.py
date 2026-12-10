"""Synthetic native cuRAMSES and lagRamses HDF5 stellar-catalogue tests."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import struct
import sys
from tempfile import TemporaryDirectory

import h5py
import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[1]
READER_PATH = PROJECT_ROOT / "tools" / "read_native_stellar_catalogue.py"


def _load_reader():
    spec = importlib.util.spec_from_file_location("read_native_stellar_catalogue", READER_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError("unable to load native stellar reader")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _record(payload: bytes) -> bytes:
    marker = struct.pack("<i", len(payload))
    return marker + payload + marker


def _part_file(path: Path, rank: int, ptype: np.ndarray, source_ids: np.ndarray, current_proper: float) -> None:
    npart = len(ptype)
    star_mask = ptype == 1
    positions = np.arange(npart, dtype=np.float64)[:, None] * 0.1 + rank * 0.01
    position_x = positions[:, 0]
    position_y = position_x + 0.1
    position_z = position_x + 0.2
    velocity_x = np.full(npart, 0.01)
    velocity_y = np.full(npart, -0.02)
    velocity_z = np.full(npart, 0.03)
    mass = np.where(star_mask, 2.0e-4, 1.0e-3)
    level = np.full(npart, 9, dtype=np.int32)
    birth_epoch = np.where(star_mask, -2.0 - np.arange(npart), 0.0)
    metallicity = np.where(star_mask, 0.01 + np.arange(npart) * 0.001, 0.0)
    birth_proper = np.where(star_mask, current_proper - 0.05 - np.arange(npart) * 0.01, 0.0)
    initial_mass = np.where(star_mask, 2.5e-4, 0.0)
    yield_index = np.where(star_mask, 0.02, 0.0)
    fields = (
        position_x,
        position_y,
        position_z,
        velocity_x,
        velocity_y,
        velocity_z,
        mass,
        source_ids.astype(np.int64),
        level,
        ptype.astype(np.int8),
        np.zeros(npart, dtype=np.float64),
        birth_epoch,
        metallicity,
        birth_proper,
        initial_mass,
        yield_index,
    )
    dtypes = ("<f8", "<f8", "<f8", "<f8", "<f8", "<f8", "<f8", "<i8", "<i4", "<i1", "<f8", "<f8", "<f8", "<f8", "<f8", "<f8")
    headers = (
        _record(struct.pack("<i", 2)),
        _record(struct.pack("<i", 3)),
        _record(struct.pack("<i", npart)),
        _record(bytes(16)),
        _record(struct.pack("<q", 3)),
        _record(struct.pack("<d", 0.0)),
        _record(struct.pack("<d", 0.0)),
        _record(struct.pack("<i", 0)),
    )
    with path.open("wb") as handle:
        for payload in headers:
            handle.write(payload)
        for values, dtype in zip(fields, dtypes, strict=True):
            handle.write(_record(np.asarray(values, dtype=dtype).tobytes()))


def _hdf5_catalogue(reader, output_dir, info, binary_rows, current_proper):
    """Translate the binary fixture's particle arrays into the native HDF5 layout."""
    part_files = [reader._scan_part_file(path) for path in reader._part_files(output_dir)]
    native_fields = {
        "x_1": "position_x", "x_2": "position_y", "x_3": "position_z",
        "v_1": "velocity_x", "v_2": "velocity_y", "v_3": "velocity_z",
        "identity": "identity", "levelp": "level", "mass": "mass", "ptypep": "ptypep",
        "birth_epoch": "birth_epoch", "tpp": "birth_proper_time", "metallicity": "metallicity",
        "mp0": "initial_mass", "indtab": "yield_table_index",
    }
    checkpoint = output_dir / "data_00001.h5"
    marker = output_dir / "COMPLETE"
    with h5py.File(checkpoint, "w") as file:
        header = file.create_group("header")
        header.attrs["ndim"] = [3]
        header.attrs["ncpu"] = [2]
        header.attrs["time"] = [-1.]
        header.attrs["aexp"] = [.5]
        header.attrs["h0"] = [68.]
        header.attrs["omega_m"] = [.3]
        header.attrs["omega_l"] = [.7]
        header.attrs["omega_k"] = [0.]
        header.attrs["boxlen"] = [1.]
        header.attrs["proper_time"] = [current_proper + .001]
        particles = file.create_group("particles")
        particles.attrs["npart_total"] = [5]
        particles.attrs["nstar_tot"] = [3]
        particles.attrs["stellar_state_schema_version"] = [1]
        particles["npart_per_cpu"] = np.array([3, 2])
        for name, field in native_fields.items():
            particles[name] = np.concatenate([reader._read_selected(part, field) for part in part_files])
        particles["ptypep"][[0, 4]] = 2  # Two cloud particles for one actual sink.
        file.create_group("sinks").attrs["nsink"] = [1]

    try:
        reader.extract_hdf5_catalogue(checkpoint)
    except ValueError as exc:
        assert "completion marker" in str(exc)
    else:
        raise AssertionError("HDF5 output with no completion marker was accepted")

    marker.write_text("00001\n")
    with h5py.File(checkpoint, "r+") as file:
        file["header"].attrs["h0"] = [67.]
    try:
        reader.extract_hdf5_catalogue(checkpoint)
    except ValueError as exc:
        assert "HDF5 h0 disagrees" in str(exc)
    else:
        raise AssertionError("HDF5 output with inconsistent H0 was accepted")
    with h5py.File(checkpoint, "r+") as file:
        file["header"].attrs["h0"] = [68.]

    hdf5_rows, manifest = reader.extract_hdf5_catalogue(checkpoint, include_velocity=True)
    assert manifest["mpi_ranks"] == 2
    assert manifest["header"]["nsink"] == 1
    assert manifest["header"]["sink_cloud_particle_count"] == 2
    assert manifest["time_semantics"]["current_proper_time_source"] == "header/proper_time"
    for name in hdf5_rows.keys() - {"age_myr"}:
        np.testing.assert_array_equal(hdf5_rows[name], binary_rows[name])
    np.testing.assert_allclose(
        hdf5_rows["age_myr"], binary_rows["age_myr"] + .001 * 4e16 / reader.SECONDS_PER_MYR,
    )

    with h5py.File(checkpoint, "r+") as file:
        del file["header"].attrs["proper_time"]
    rows, manifest = reader.extract_hdf5_catalogue(checkpoint, info)
    assert manifest["time_semantics"]["current_proper_time_source"] == "cosmology_reconstruction_from_info"
    np.testing.assert_array_equal(rows["age_myr"], binary_rows["age_myr"])

    with h5py.File(checkpoint, "r+") as file:
        file["particles/ptypep"][:] = 0
        file["particles"].attrs["nstar_tot"] = [0]
    rows, manifest = reader.extract_hdf5_catalogue(checkpoint)
    assert manifest["star_count"] == 0
    assert rows["source_id"].size == rows["age_myr"].size == 0


def main() -> None:
    reader = _load_reader()
    with TemporaryDirectory() as temporary_directory:
        root = Path(temporary_directory)
        output_dir = root / "output_00001"
        output_dir.mkdir()
        info = output_dir / "info_00001.txt"
        info.write_text(
            "aexp = 0.5\n"
            "time = -1.0\n"
            "H0 = 68.0\n"
            "omega_m = 0.3\n"
            "omega_l = 0.7\n"
            "omega_k = 0.0\n"
            "unit_l = 1.0e24\n"
            "unit_d = 1.0e-27\n"
            "unit_t = 1.0e16\n"
        )
        info_values = reader._read_info(info)
        current_proper = reader._proper_time_code_from_aexp(info_values, -1.0, 0.0)
        _part_file(
            output_dir / "part_00001.out00001",
            1,
            np.array([0, 1, 1], dtype=np.int8),
            np.array([11, 12, 13], dtype=np.int64),
            current_proper,
        )
        _part_file(
            output_dir / "part_00001.out00002",
            2,
            np.array([1, 0], dtype=np.int8),
            np.array([14, 15], dtype=np.int64),
            current_proper,
        )
        rows, manifest = reader.extract_catalogue(output_dir, info, include_velocity=True)
        assert rows["source_id"].tolist() == [12, 13, 14]
        assert np.all(rows["age_myr"] > 0.0)
        assert manifest["star_count"] == 3
        assert manifest["header"]["nstar_tot_record_bytes"] == 8
        assert manifest["source_catalogue"]["photon_luminosity_assigned"] is False
        output = root / "stars.csv"
        metadata = root / "stars.json"
        reader.write_catalogue(output, metadata, rows, manifest, include_velocity=True)
        payload = json.loads(metadata.read_text())
        assert payload["catalogue_csv_sha256"] == __import__("hashlib").sha256(output.read_bytes()).hexdigest()
        assert len(output.read_text().splitlines()) == 4
        _hdf5_catalogue(reader, output_dir, info, rows, current_proper)
    print("NATIVE_STELLAR_CATALOGUE_TEST_OK stars=3 velocity=1 binary_and_hdf5=1")


if __name__ == "__main__":
    main()
