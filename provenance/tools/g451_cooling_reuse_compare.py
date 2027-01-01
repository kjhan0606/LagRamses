"""Compare both native QUMOND cooling replays field by field."""
import h5py
import json
import numpy as np
from pathlib import Path
import re
import sys
from check_qumond_cosmo_step import records


def compare(root):
    names = ("baseline", "reused")
    logs = {a: (root / a / "rank_0.log").read_text() for a in names}
    arrays = {}
    for label in ("before", "after"):
        marker = "RAR_GLOBAL_INVENTORY_V2" + label + "_cooling"
        a, b = (records(logs[arm], marker, 36) for arm in names)
        if not len(a) or not np.isfinite(a).all() or not np.all(a[:, 4] == 19):
            raise ValueError("Missing cooling inventory")
        np.testing.assert_array_equal(a, b)
        arrays[label] = a

    before, after = (arrays[label] for label in ("before", "after"))
    np.testing.assert_array_equal(before[:, :5], after[:, :5])
    reuse = 0
    for i, j in zip(range(len(after) - 1), range(1, len(before)), strict=True):
        if after[i, 0] == before[j, 0]:
            np.testing.assert_equal(after[i, 3], before[j, 3] + 1)
            np.testing.assert_array_equal(np.delete(after[i], 3), np.delete(before[j], 3))
            reuse += 1
    if not reuse or not np.any(before[:, 9] != after[:, 9]):
        raise ValueError("Expected repeated inventories and a nonzero cooling/heating update")

    files = tuple(root / arm / "output_00001/data_00001.h5" for arm in names)
    snapshot = compare_native_snapshots(files)
    if snapshot["step"] != 8 or snapshot["stars"] <= 0 or snapshot["sinks"] <= 0:
        raise ValueError("The replay did not reach the tested stellar and sink state")
    ticks = {arm: [float(x) for x in re.findall(r"Time elapsed since last coarse step:\s+([0-9.]+)", log)]
             for arm, log in logs.items()}
    if any(len(t) != 8 for t in ticks.values()):
        raise ValueError("Incomplete timing record")
    return dict(snapshot, cooling_records_per_arm=2 * len(before),
                avoided_whole_box_reductions_per_arm=reuse, coarse_step_seconds=ticks)


def compare_native_snapshots(files, *, relative_roundoff=0.):
    """Compare native fields in the same layout, with exact metadata and identities."""
    worst = 0.
    n_data = 0
    n_groups = 0
    with h5py.File(files[0], "r") as left, h5py.File(files[1], "r") as right:
        all_paths = ([], [])
        for f, keys in zip((left, right), all_paths, strict=True):
            f.visit(keys.append)
        if all_paths[0] != all_paths[1]:
            raise ValueError("HDF5 field paths differ")
        for path in ["", *all_paths[0]]:
            a, b = (f[path] if path else f for f in (left, right))
            if type(a) != type(b) or a.attrs.keys() != b.attrs.keys():
                raise ValueError(f"HDF5 metadata differ at {path}")
            for attr in a.attrs:
                np.testing.assert_array_equal(a.attrs[attr], b.attrs[attr], err_msg=f"{path}/{attr}")
            if isinstance(a, h5py.Dataset):
                if a.dtype != b.dtype or a.shape != b.shape:
                    raise ValueError(f"HDF5 dtype or shape differs at {path}")
                left_values, right_values = a[()], b[()]
                if relative_roundoff and a.size and np.issubdtype(a.dtype, np.floating):
                    scale = max(np.max(abs(left_values)), np.max(abs(right_values)), np.finfo(float).tiny)
                    relative = float(np.max(abs(left_values - right_values)) / scale)
                    if not np.isfinite(relative) or relative > relative_roundoff:
                        raise ValueError(f"Native dataset {path} differs by {relative:g}")
                    worst = max(worst, relative)
                else:
                    np.testing.assert_array_equal(left_values, right_values, err_msg=path)
                n_data += 1
            else:
                n_groups += 1
        header = left["header"].attrs
        stars = int(left["particles"].attrs["nstar_tot"].item())
        sinks = int(left["sinks"].attrs["nsink"].item())
        step = int(header["nstep_coarse"].item())
        aexp = float(header["aexp"].item())
    result = dict(step=step, aexp=aexp, stars=stars, sinks=sinks, datasets=n_data, groups=n_groups,
                  snapshot_file_bytes=[f.stat().st_size for f in files])
    if relative_roundoff:
        result["max_relative_field_difference"] = worst
    return result


if __name__ == '__main__':
    print(json.dumps(compare(Path(sys.argv[1])), indent=2, allow_nan=False))
