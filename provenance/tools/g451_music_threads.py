"""Compare G451 realizations before changing lagMUSIC's thread count."""
from contextlib import ExitStack
import json
import os
from pathlib import Path
import struct
import sys

import numpy as np

from g451_noise_prefix import compare as compare_noise
from lcdm_g434_music_replay import FieldDifference, open_field, read_plane


def compare_field(a, b):
    with ExitStack() as stack:
        first, header, (nx, ny, nz) = open_field(stack, a)
        second, check, _ = open_field(stack, b)
        if header != check:
            raise ValueError(f"GRAFIC geometry differs for {b}")
        difference = FieldDifference()
        density = a.name == "ic_deltab"
        for _ in range(nz):
            difference.add(read_plane(first, nx * ny, a), read_plane(second, nx * ny, b), density)
    return difference.report(density)


def check(source, candidate):
    names = {Path(row.split()[1]) for row in (source / "fields.sha256").read_text().splitlines()}
    generated = {p.relative_to(candidate) for model in ("l", "q")
                 for p in (candidate / model / "ics").glob("level_*/ic_*")}
    if names != generated:
        raise ValueError("GRAFIC file inventories differ")
    fields = {}
    for name in sorted(names):
        fields[str(name)] = compare_field(source / name, candidate / name)

    white_noise = {}
    # The two realizations use the same grid origins and dimensions.
    origin = np.zeros(3, dtype=int)
    for level in range(8, 13):
        name = f"wnoise_{level:04d}.bin"
        first, second = (root / "l" / name for root in (source, candidate))
        with first.open("rb") as stream:
            shape = struct.unpack("<3i", stream.read(12))
        geometry = (origin, shape)
        white_noise[level] = compare_noise(first, second, geometry, geometry, level)

    exact = [str(name) for name in names if name.name in ("ic_refmap", "ic_pvar_00001")]
    max_field_l2 = max(row["relative_l2"] or 0. for row in fields.values())
    max_noise_l2 = max(row["relative_l2"] for row in white_noise.values())
    unchanged_masks = all(fields[name]["float32_bits_changed"] == 0 for name in exact)
    new_nonpositive = sum(row.get("newly_nonpositive_density", 0) for row in fields.values())
    new_zero_field_signal = any(row["relative_l2"] is None and row["max_abs_change"] > 0
                                for row in fields.values())
    within_tolerance = max_field_l2 <= 5.e-7 and max_noise_l2 <= 1.e-12
    return dict(threads=int(os.environ.get("OMP_NUM_THREADS", 4)), fields=fields, white_noise=white_noise, masks_match=unchanged_masks,
                max_field_l2=max_field_l2, max_noise_l2=max_noise_l2,
                new_nonpositive_density=new_nonpositive,
                new_zero_field_signal=new_zero_field_signal,
                passed=within_tolerance and unchanged_masks and new_nonpositive == 0
                and not new_zero_field_signal)


if __name__ == "__main__":
    assert __debug__
    result = check(Path(sys.argv[1]), Path.cwd())
    print(json.dumps(result, allow_nan=False, indent=2))
    if not result["passed"]:
        raise SystemExit("Thread comparison did not reproduce the reference fields")
