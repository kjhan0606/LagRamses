"""Compare the compiled gas and mask readers with individual GRAFIC records."""

import argparse
from contextlib import ExitStack
from itertools import product
from math import isclose
import os
from pathlib import Path
import struct
import subprocess
import tempfile


FIELDS = ("deltab", "velbx", "velby", "velbz", "refmap")
HEADER = struct.Struct("<3i9f")
INT = struct.Struct("<i")
FLOAT = struct.Struct("<f")


def record(payload):
    marker = INT.pack(len(payload))
    return marker + payload + marker


def write_fixture(root, layout, omega_m=0.0493017):
    for name, dims, dx, origin in (("base", (8, 8, 8), 2.0, (0, 0, 0)),
                                   ("fine", (4, 6, 8), 1.0, (2, 4, 6))):
        for field in FIELDS:
            path = root / name / ("ic_" + field)
            if layout != "single":
                directory = field.replace("velb", "velc") if layout == "legacy" else field
                path = path.parent / ("dir_" + directory) / (path.name + ".00001")
            path.parent.mkdir(exist_ok=True, parents=True)
            header = HEADER.pack(*dims, dx, *origin, 0.02, omega_m, 1-omega_m, 67.36, 0.0493017)
            with path.open("xb") as stream:
                stream.write(record(header))
                for z in range(dims[2]):
                    plane = []
                    for y, x in product(range(dims[1]), range(dims[0])):
                        value = 1 + x + 4*y + 32*z
                        if field == "refmap":
                            plane.append(float(value % 3 != 0))
                        elif field == "deltab":
                            plane.append(value / 1024)
                        else:
                            plane.append(value * {"velbx": 1, "velby": -2, "velbz": 3}[field])
                    stream.write(record(struct.pack(f"<{len(plane)}f", *plane)))


def read_header(stream):
    if INT.unpack(stream.read(4))[0] != HEADER.size:
        raise ValueError("expected extended GRAFIC header")
    values = HEADER.unpack(stream.read(HEADER.size))
    if INT.unpack(stream.read(4))[0] != HEADER.size:
        raise ValueError("incomplete GRAFIC header")
    return values


def sample(stream, dims, x, y, z, dtype=FLOAT):
    nx, ny, nz = dims
    if not (0 <= x < nx and 0 <= y < ny and 0 <= z < nz):
        return 0.
    plane_size = nx * ny * dtype.size
    plane_start = HEADER.size + 8 + z * (plane_size + 8)
    stream.seek(plane_start)
    if INT.unpack(stream.read(4))[0] != plane_size:
        raise ValueError("bad GRAFIC plane marker")
    stream.seek(plane_start + 4 + (x + y*nx)*dtype.size)
    return dtype.unpack(stream.read(dtype.size))[0]


def verify(binary, root, layout, base_level):
    split = layout != "single"
    result = subprocess.run([binary, str(base_level), "split" if split else "single"],
                            cwd=root, env={**os.environ, "OMP_NUM_THREADS": "1"},
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
    with ExitStack() as stack:
        paths = [(root / "fine").glob(f"dir_*/ic_{field}.00001") if split
                 else [root / "fine" / ("ic_" + field)] for field in FIELDS]
        streams = []
        for matches in paths:
            path, = matches
            streams.append(stack.enter_context(path.open("rb")))
        header = read_header(streams[0])
        if any(read_header(stream) != header for stream in streams[1:]):
            raise ValueError("inconsistent field geometry")
        dims, dx = header[:3], header[3]
        origin = tuple(round(offset/dx) for offset in header[4:7])
        a, om, _, h0, ob = header[7:]
        velocity_unit = h0 * dx * 2**(base_level + 1) / a
        interior = (0, 0, 0)
        starts = [interior, tuple(2*(n//4) for n in dims), tuple(n-2 for n in dims)]
        for axis in range(3):
            for edge in (-2, dims[axis]):
                starts.append(tuple(edge if d == axis else 0 for d in range(3)))
        expected = {tuple(i+j for i, j in zip(first, child)) for first in starts
                    for child in product((0, 1), repeat=3)}
        seen = set()
        flagged = outside = 0
        for line in result.stdout.splitlines():
            if not line.startswith("GRAFIC_CELL "):
                continue
            _, x, y, z, mask, *gas = line.split()
            pos = tuple(int(v)-o for v, o in zip((x,y,z), origin))
            if pos in seen:
                raise AssertionError(f"repeated cell {pos}")
            seen.add(pos)
            delta, vx, vy, vz, flag = [sample(s, dims, *pos) for s in streams]
            density = max(1+delta, 0.1) * ob/om
            reference = [density, *(density*v/velocity_unit for v in (vx,vy,vz))]
            if len(gas) != 4 or int(mask) != flag or not all(
                    isclose(float(v), ref, rel_tol=2e-12, abs_tol=1e-17) for v, ref in zip(gas, reference)):
                raise AssertionError(f"{layout} cell {pos}: read {gas}, mask {mask}; expected {reference}, mask {flag}")
            flagged += int(mask)
            outside += int(any(k<0 or k>=n for k,n in zip(pos,dims)))
        if seen != expected or not flagged or not outside:
            raise AssertionError(f"incomplete coverage: {len(seen)} cells, {flagged} flags, {outside} outside")
        print(f"PASS {layout}: {len(seen)} gas and mask cells, {outside} outside, {flagged} marked")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("binary", type=Path)
    cli.add_argument("--archive", type=Path, help="optional original level_008 and level_009 GRAFIC parent directory")
    args = cli.parse_args()
    binary = args.binary.resolve(strict=True)
    for layout in ("single", "split", "legacy"):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_fixture(root, layout)
            verify(binary, root, layout, 3)
    if args.archive:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, level in (("base", 8), ("fine", 9)):
                (root / name).symlink_to((args.archive / f"level_{level:03d}").resolve(strict=True))
            verify(binary, root, "single", 8)


if __name__ == "__main__":
    main()
