"""Check initialized CDM particle masses, coordinates, velocities and identities."""

import argparse
from contextlib import ExitStack
from itertools import product
from math import isclose
import os
from pathlib import Path
import struct
import subprocess
import tempfile

from check_grafic_zoom_reader import FLOAT, HEADER, read_header, record, sample, write_fixture


ID = struct.Struct("<q")
AXES = "xyz"


def field_path(directory, name, split):
    if split:
        return directory / ("dir_" + name) / ("ic_" + name + ".00001")
    return directory / ("ic_" + name)


def fixture(root, split, positions, ids):
    write_fixture(root, "split" if split else "single", omega_m=0.315)
    for name in ("base", "fine"):
        directory = root / name
        with field_path(directory, "deltab", split).open("rb") as source:
            header = read_header(source)
        nx, ny, nz = header[:3]
        fields = ["velc" + d for d in AXES]
        if name in positions:
            fields.extend("posc" + d for d in AXES)
        if ids:
            fields.append("particle_ids")
        for field in fields:
            path = field_path(directory, field, split)
            path.parent.mkdir(exist_ok=True)
            with path.open("xb") as dest:
                dest.write(record(HEADER.pack(*header)))
                for k in range(nz):
                    plane = bytearray()
                    for j, i in product(range(ny), range(nx)):
                        index = 1 + i + nx*(j + ny*k)
                        if field == "particle_ids":
                            plane.extend(ID.pack(2**33 + (name == "fine")*1024 + index))
                        else:
                            amplitude = {"x": 1.25, "y": -0.75, "z": 0.5}[field[-1]]
                            scale = 0.0002 if field.startswith("pos") else 0.125
                            plane.extend(FLOAT.pack(index*amplitude*scale))
                    dest.write(record(plane))


def verify(binary, root, split, levelmin, mode="particles", reject_ids=False):
    result = subprocess.run([binary, str(levelmin), "split" if split else "single", mode],
                            env={**os.environ, "OMP_NUM_THREADS": "1"}, cwd=root, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if reject_ids:
        if (result.returncode == 0 or "Missing GRAFIC particle ID outside file coverage" not in result.stdout
                or "GRAFIC_PART " in result.stdout):
            raise AssertionError("missing ID coverage did not stop particle initialization")
        return
    if result.returncode or "GRAFIC_VFACT " not in result.stdout:
        raise RuntimeError(result.stdout[-4000:])
    vfact, = [float(line.split()[1]) for line in result.stdout.splitlines() if line.startswith("GRAFIC_VFACT ")]
    with ExitStack() as stack:
        fields = {}
        headers = {}
        for lev, dirname in enumerate(("base", "fine"), levelmin):
            table = fields[lev] = {}
            for name in ["velc"+d for d in AXES] + ["posc"+d for d in AXES] + ["particle_ids"]:
                path = field_path(root / dirname, name, split)
                if path.exists():
                    table[name] = stack.enter_context(path.open("rb"))
                    header = read_header(table[name])
                    if headers.setdefault(lev, header) != header:
                        raise ValueError("inconsistent GRAFIC field headers")
        seen = set()
        outside = 0
        for line in result.stdout.splitlines():
            if not line.startswith("GRAFIC_PART "):
                continue
            _, lev, x, y, z, pid, ptype, mass, *phase = line.split()
            lev = int(lev)
            absolute = tuple(map(int, (x,y,z)))
            key = (lev, absolute)
            if key in seen or int(ptype) != 0:
                raise AssertionError(f"duplicate source cell or wrong CDM type at {key}")
            seen.add(key)
            header, table = headers[lev], fields[lev]
            dims, dx = header[:3], header[3]
            index = tuple(i-round(off/dx) for i, off in zip(absolute, header[4:7]))
            is_outside = any(i<0 or i>=n for i,n in zip(index, dims))
            outside += is_outside
            a, om, _, h0, ob = header[7:]
            n = 2**lev
            if "particle_ids" in table:
                expected_id = sample(table["particle_ids"], dims, *index, dtype=ID)
            else:
                expected_id = len(seen)
            if int(pid) != expected_id or not isclose(float(mass), (1-ob/om)/n**3, rel_tol=2e-13):
                raise AssertionError(f"incorrect particle mass or ID at {key}")
            xyz, vel = [], []
            for d, i in zip(AXES, absolute):
                speed = sample(table["velc"+d], dims, *index) * a/(h0*n*dx)
                disp = speed/vfact
                if "posc"+d in table:
                    disp = sample(table["posc"+d], dims, *index) / (n*dx*h0/100)
                xyz.append(((i+0.5)/n + FLOAT.unpack(FLOAT.pack(disp))[0]) % 1)
                vel.append(speed)
            measured = list(map(float, phase))
            if len(measured) != 6 or any(not isclose(v,e,rel_tol=6.1e-8,abs_tol=2e-15)
                                         for v,e in zip(measured[3:],vel)) or any(
                    abs(v-e)>2e-13 for v,e in zip(measured[:3],xyz)):
                raise AssertionError(f"particle {key}: read {measured}, expected {xyz+vel}")
        interior_only = mode == "interior-ids"
        if len(seen) != (32 if interior_only else 80) or outside != (0 if interior_only else 48):
            raise AssertionError(f"incomplete particle sample: {len(seen)} particles, {outside} outside")
        print(f"PASS {root.name} {'split' if split else 'single'}: {len(seen)} CDM particles, {outside} outside")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("binary", type=Path)
    cli.add_argument("--archive", type=Path, help="original mixed-matter GRAFIC level_008 and level_009 parent")
    args = cli.parse_args()
    binary = args.binary.resolve(strict=True)
    with tempfile.TemporaryDirectory() as tmp:
        for label, split, positions, ids in (
                ("fine-displacements", False, {"fine"}, False),
                ("base-displacements", False, {"base"}, False),
                ("split-velocities", True, set(), False),
                ("file-ids", False, {"fine", "base"}, True),
                ("split-ids", True, set(), True)):
            case = Path(tmp)/label
            fixture(case, split, positions, ids)
            verify(binary, case, split, 3, "interior-ids" if ids else "particles")
            if ids:
                verify(binary, case, split, 3, reject_ids=True)
        if args.archive:
            case = Path(tmp)/"archive"
            case.mkdir()
            for name, level in (("base", 8), ("fine", 9)):
                (case/name).symlink_to((args.archive/f"level_{level:03d}").resolve(strict=True))
            verify(binary, case, False, 8)


if __name__ == "__main__":
    main()
