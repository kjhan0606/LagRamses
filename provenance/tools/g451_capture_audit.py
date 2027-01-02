"""Inventory every discrepancy in the two endpoints of the 1921491 capture test."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np


def compare(left, right):
    paths, other = [], []
    left.visit(paths.append)
    right.visit(other.append)
    if paths != other:
        raise ValueError("Unequal HDF5 inventories")
    attributes, datasets = {}, {}
    nattr = ndata = 0
    for key in ["/", *paths]:
        a, b = left[key], right[key]
        if type(a) != type(b) or set(a.attrs) != set(b.attrs):
            raise ValueError(f"Unequal schema at {key}")
        for name in a.attrs:
            nattr += 1
            x, y = (np.asarray(obj.attrs[name]) for obj in (a, b))
            if x.dtype != y.dtype or x.shape != y.shape:
                raise ValueError(f"Attribute type or shape at {key}/{name}")
            if x.dtype.kind in "fc" and not (np.isfinite(x).all() and np.isfinite(y).all()):
                raise ValueError(f"Nonfinite {key}/{name}")
            if not np.array_equal(x, y):
                attributes[key+"/"+name] = [str(v.tolist())[:512] for v in (x, y)]
        if not isinstance(a, h5py.Dataset):
            continue
        ndata += 1
        if a.dtype != b.dtype or a.shape != b.shape:
            raise ValueError(f"Dataset type or shape at {key}")
        x, y = a[()], b[()]
        if a.dtype.kind in "fc" and not (np.isfinite(x).all() and np.isfinite(y).all()):
            raise ValueError(f"Nonfinite {key}")
        if not np.array_equal(x, y):
            delta = dict(elements=a.size, unequal=int(np.count_nonzero(x != y)), dtype=str(a.dtype))
            if a.dtype.kind == "f":
                peak = max(float(np.abs(x).max()), float(np.abs(y).max()))
                absolute = float(np.max(abs(x-y)))
                delta.update(absolute=absolute, scaled=absolute/peak)
            datasets[key] = delta
    return dict(attributes=nattr, datasets=ndata, changed_attributes=attributes, changed_datasets=datasets)


def grids(handle):
    h = handle["header"].attrs
    ncpu = h["ncpu"].item()
    counts = np.zeros(ncpu, dtype=np.int64)
    levels = {}
    for name, group in handle["amr"].items():
        row = group["ngrid_per_cpu"][:]
        total = int(group.attrs["ngrid_total"].item())
        if (row.shape != (ncpu,) or row.dtype.kind not in "iu" or (row < 0).any()
                or row.sum() != total or group["son_flag"].size != total*8
                or any(group["xg_"+i].size != total for i in "123")):
            raise ValueError(f"Bad AMR counts at {name}")
        counts += row.astype(np.int64)
        levels[name] = row.tolist()
    return dict(ngrid_current=int(h["ngrid_current"].item()), step=int(h["nstep_coarse"].item()),
                owned_per_rank=counts.tolist(), levels=levels)


def diagnose(root):
    from g451_q_capture_check import check_seeded, read_arm, output
    result = {}
    with h5py.File(output(root/"continuous", 2)) as a, h5py.File(output(root/"resume", 2)) as b:
        result["endpoints"] = compare(a, b)
        result["continuous"] = grids(a)
        result["restarted"] = grids(b)
    with h5py.File(output(root/"continuous", 1)) as parent:
        result["cut"] = grids(parent)
    for arm, capture, expected in (("serial", True, 1), ("continuous", True, 1),
                                   ("separated", False, 2), ("resume", False, 1)):
        result[arm+"_event"] = read_arm(root/arm, capture, expected)
    Path("comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    # Evaluate the separate live stellar restart even when the strict HDF5 check failed.
    try:
        seeded = dict(accepted=True, report=check_seeded(root/"seeded/run"))
    except (AssertionError, ValueError) as error:
        seeded = dict(accepted=False, error=str(error))
    Path("seeded.json").write_text(json.dumps(seeded, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    diagnose(Path(sys.argv[1]))
