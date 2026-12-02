#!/usr/bin/env python3
"""Check the archived RAR level-8 white noise after periodic registration."""

import argparse
from hashlib import sha256
import json
import mmap
from pathlib import Path
import re
import struct


CASES = (
    ("uniform_lcdm", "qumond_lcdm_grafic_z49_n256_1260246", "work_lcdm", "lcdm_music.out"),
    ("uniform_qumond", "qumond_lcdm_grafic_z49_n256_1260246", "work_qumond", "qumond_music.out"),
    ("qumond_zoom", "q_z4_zoom_ellipsoid_1269585", "work", "music.log"),
    ("group434_lcdm_zoom", "lcdm_g434_multifluid_l12_1594575", "g434", "music.log"),
)
HEADER = struct.Struct("<3I")
GRID_SIZE = 256
COORDINATES = re.compile(r"Domain will be shifted by \(\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\)")


def registered_hash(data, shift, side):
    checksum = sha256(data[:HEADER.size])
    row_bytes = side * 8
    z_offset = (shift[2] % side) * 8
    # The cache packs z fastest and starts at parent index -shift.
    for x in range(side):
        x_box = (x + shift[0]) % side
        for y in range(side):
            y_box = (y + shift[1]) % side
            offset = HEADER.size + (x_box * side + y_box) * row_bytes
            checksum.update(data[offset + z_offset:offset + row_bytes])
            checksum.update(data[offset:offset + z_offset])
    return checksum.hexdigest()


def inspect(root, label, name, subdir, logname):
    run = root / name
    log = run / logname
    matches = COORDINATES.findall(log.read_text())
    if label.startswith("uniform_") and not matches:
        # The two archived uniform configurations use levelmin=levelmax=8
        # and the default force_shift=false. MUSIC disables their shift.
        shift = (0, 0, 0)
    elif len(matches) == 1:
        shift = tuple(map(int, matches[0]))
    else:
        raise ValueError(f"Ambiguous or missing domain shift in {log}")
    path = run / subdir / "wnoise_0008.bin"
    rows = [line.split(maxsplit=1) for line in (run / "artifacts.sha256").read_text().splitlines()]
    hashes = [digest for digest, filename in rows if run / filename == path]
    if len(hashes) != 1:
        raise ValueError(f"Expected one archived checksum for {path}")
    with path.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as data:
        expected_size = HEADER.size + 8 * GRID_SIZE**3
        if len(data) != expected_size or HEADER.unpack_from(data) != (GRID_SIZE,) * 3:
            raise ValueError(f"Expected a compact 256^3 double-precision grid in {path}")
        original = sha256(data).hexdigest()
        if original != hashes[0]:
            raise ValueError(f"Archived checksum mismatch for {path}")
        registered = registered_hash(data, shift, GRID_SIZE)
    return {
        "file": str(path.relative_to(root)),
        "shift_log": str(log.relative_to(root)),
        "domain_shift_xyz_cells": shift,
        "raw_sha256": original,
        "registered_sha256": registered,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("initial_conditions", type=Path)
    args = parser.parse_args()
    cases = {case[0]: inspect(args.initial_conditions, *case) for case in CASES}
    identical = len({entry["registered_sha256"] for entry in cases.values()}) == 1
    print(json.dumps({"grid": [GRID_SIZE] * 3, "cases": cases, "registered_hashes_match": identical}, indent=2))
    return 0 if identical else 1


if __name__ == "__main__":
    raise SystemExit(main())
