"""Validate the HDF5 grid counter and compare the G451 capture by particle identity."""
import json
from pathlib import Path

import h5py
import numpy as np

from g451_capture_audit import compare, grids
from g451_capture_rows import align, read
from g451_q_capture_check import check, output


def header(handle):
    counts = grids(handle)
    if counts["ngrid_current"] != counts["owned_per_rank"][0]:
        raise ValueError("Header does not count the first rank's owned octs")
    return counts


def aligned_difference(raw, families, tolerance):
    """Preserve the original metadata, field and tolerance checks after matching rows."""
    if raw["changed_attributes"]:
        raise ValueError(f"Changed HDF5 attributes: {raw['changed_attributes']}")
    if (not np.isfinite(tolerance) or not 0 < tolerance <= 1.e-6
            or set(families) != {"stars", "cloud"}):
        raise ValueError("Incomplete families or invalid tolerance")
    peak = 0.
    for key, values in raw["changed_datasets"].items():
        group, _, column = key.partition("/")
        if group == "particles" and all(column in family["fields"] for family in families.values()):
            continue
        if (group not in ("gravity", "hydro", "sinks") or "scaled" not in values
                or not 0 <= values["scaled"] <= tolerance):
            raise ValueError("Changed structure, exact field or excess residual at "+key)
        peak = max(peak, values["scaled"])
    for name, family in families.items():
        for key, row in family["fields"].items():
            # Integer fields must agree and include the original signed 64-bit IDs.
            change = row.get("scaled", row["unequal"])
            if not 0 <= change <= tolerance:
                raise ValueError(f"Excess residual for {name}/{key}")
            peak = max(peak, change)
    return peak


def endpoints(files, *, relative_roundoff):
    with h5py.File(files[0]) as a, h5py.File(files[1]) as b:
        ha, hb = header(a), header(b)
        if ha != hb or ha["step"] != 4:
            raise ValueError("Different final mesh or step")
        for f in (a, b):
            for key, expected in (("qumond_source_mode", 139), ("qumond_source_generation", 4)):
                if f["header"].attrs[key].item() != expected:
                    raise ValueError("Unexpected final "+key)
            if f["sinks"].attrs["nsink"].item() != 1:
                raise ValueError("Expected one remnant")
        raw = compare(a, b)
        pair = read(a), read(b)
        families = dict(stars=align(*pair, 1), cloud=align(*pair, 2))
        maximum = aligned_difference(raw, families, relative_roundoff)
        return dict(step=ha["step"], sinks=1, grid=ha, attributes=raw["attributes"],
                    datasets=raw["datasets"], differences_in_storage_order=raw["changed_datasets"],
                    aligned=families, max_scaled_difference=maximum)


def verify(root):
    result = check(root, comparator=endpoints)
    for key, path in (("cut", root/"continuous"), ("seeded", root/"seeded/run")):
        with h5py.File(output(path, 1 if key == "cut" else 2)) as f:
            result[key+"_grid"] = header(f)
    return result


if __name__ == "__main__":
    print(json.dumps(verify(Path.cwd()), indent=2, allow_nan=False))
