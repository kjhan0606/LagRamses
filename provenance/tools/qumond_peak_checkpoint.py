"""Check whether the first L13 checkpoint covers the registered MUSIC cells."""
from contextlib import ExitStack
import json
from pathlib import Path
import struct

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import cell_keys, read_grid_keys, verify_nested_mesh
from lcdm_g434_music_replay import open_field, read_plane


def marked_oct_keys(path, registration):
    spec = registration["levels"]["13"]
    with ExitStack() as stack:
        stream, header, shape = open_field(stack, path)
        if list(shape) != spec["shape_xyz"] or any(n % 2 for n in shape):
            raise ValueError("Unexpected L13 patch shape")
        dx, *corner = struct.unpack("<3i9f", header)[3:7]
        if dx <= 0:
            raise ValueError("Invalid GRAFIC cell size")
        offset = np.array(corner) / dx
        np.testing.assert_allclose(offset, np.rint(offset), atol=0.001, rtol=0)
        origin = np.rint(offset).astype(np.int64)
        if np.any(origin % 2):
            raise ValueError("L13 mask is not aligned to parent cells")
        nx, ny, nz = shape
        keys = []
        for z in range(0, nz, 2):
            pair = np.stack([read_plane(stream, nx*ny, path) for _ in range(2)])
            if not np.isin(pair, (0, 1)).all():
                raise ValueError("Nonbinary L13 mask")
            counts = pair.reshape(2, ny//2, 2, nx//2, 2).sum(axis=(0, 2, 4))
            if not np.isin(counts, (0, 8)).all():
                raise ValueError("Partially marked L13 oct")
            y, x = np.nonzero(counts)
            xyz = np.column_stack((x, y, np.full_like(x, z//2)))
            keys.append(cell_keys((xyz + origin//2) % 4096, 4096))
    keys = np.unique(np.concatenate(keys))
    if keys.size * 8 != spec["marked_cells"]:
        raise ValueError("L13 mask differs from registration")
    peak = np.floor(np.asarray(registration["shifted_peak_box"])*4096).astype(np.int64)
    if cell_keys(peak[None, :], 4096)[0] not in keys:
        raise ValueError("Registered peak is outside the L13 mask")
    return keys


def check_mesh(snapshot, summary, top):
    header = snapshot["header"].attrs
    np.testing.assert_allclose(header["aexp"].item(), summary["final_scale_factor"], atol=0, rtol=1e-12)
    np.testing.assert_equal(header["nstep_coarse"].item(), summary["final_coarse_step"])
    leaves = 0
    for level in range(8, top+1):
        keys, _ = read_grid_keys(snapshot, level)
        if level == 8:
            np.testing.assert_equal(keys.size, 128**3)
        else:
            verify_nested_mesh(snapshot, level, keys)
        flags = snapshot[f"amr/level_{level}/son_flag"][:]
        if flags.size != 8*keys.size or (level == top and np.any(flags)):
            raise ValueError("Incomplete AMR hierarchy")
        leaves += flags.size - np.count_nonzero(flags)
    np.testing.assert_equal(leaves, summary["final_leaves"])
    return keys


def coverage(expected, measured):
    missing = np.setdiff1d(expected, measured, assume_unique=True)
    return dict(marked_cells=int(expected.size*8), missing_cells=int(missing.size*8),
                extra_cells=int((measured.size-expected.size+missing.size)*8))


if __name__ == "__main__":
    registered = json.loads(Path("registration.json").read_text())
    expected = marked_oct_keys(Path("ic13/ic_refmap"), registered)
    with h5py.File("output_00001/data_00001.h5") as snapshot:
        measured = check_mesh(snapshot, json.loads(Path("summary.json").read_text()), 13)
    report = coverage(expected, measured)
    print(json.dumps(report, indent=2))
    if report["missing_cells"]:
        raise ValueError("First checkpoint lost registered L13 cells")
