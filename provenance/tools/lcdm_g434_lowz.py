"""Explicit oxygen-only pre-enrichment for a fixed reader sensitivity test."""
import argparse
import hashlib
import json
from pathlib import Path
import struct

from lcdm_g434_metal_layout import LEVELS, scalar_layout, stage, uniform_files, verify

ARCHIVE = Path(__file__).resolve().parents[1]/"results/lcdm_g434_enclosing_z99_1746560"


def fractions(z=2.**-26):
    def single(x):
        return struct.unpack("<f",struct.pack("<f",x))[0]
    # GRAFIC passive indices 1,2,3,6 map to hydro Z,H,He,O in 6,7,8,11.
    fields = {1:z,2:.75,3:.25-z,6:z}
    stored = {slot:single(x) for slot,x in fields.items()}
    if (not 1.e-11 <= z <= .03 or stored!=fields or stored[1]!=stored[6]
            or stored[2]+stored[3]+stored[1]!=1.):
        raise ValueError("Unsupported or inexact binary32 mixture")
    return stored


def reader_fields(zero=False):
    # Only used with star formation and sinks off. Keep zero outside fractions().
    return {1:0.,2:.75,3:.25,6:0.} if zero else fractions()


def storage():
    geometry = json.loads((ARCHIVE/"measured/geometry_z99.json").read_text())
    total = 0
    for level in LEVELS:
        x,y,z = geometry["levels"][str(level)]["shape_xyz"]
        total += 56+z*(8+4*x*y)
    return total*len(fractions())


def check(root, *, zero=False):
    layout = scalar_layout((root/"effective.nml").read_text())
    if layout["metal_slot"]!=6 or layout["mask_slot"]!=18:
        raise ValueError("Expected separate metal and mask slots")
    fields = reader_fields(zero)
    expected = {f"ic_pvar_{slot:05d}" for slot in (*fields,13)}
    size = 0
    for level in LEVELS:
        folder = root/f"ic{level}"
        if {p.name for p in folder.glob("ic_pvar_*")}!=expected:
            raise ValueError("Unexpected pre-enrichment fields")
        mask = (folder/"ic_refmap").resolve(strict=True).with_name("ic_pvar_00001")
        if not (folder/"ic_pvar_00013").samefile(mask):
            raise ValueError("Incorrect mask source")
        uniform_files(folder,fields,check=True)
        size += sum((folder/f"ic_pvar_{slot:05d}").stat().st_size for slot in fields)
    return dict(scope="fixed reader without live sources",zero_control=zero,
                passive_fractions=fields,mask_slot=18,bytes_written=size)


def prepare(root, source, *, zero=False):
    manifest = ARCHIVE/"reader_1746923/selected_inputs.sha256"
    if (root/"selected_inputs.sha256").read_bytes()!=manifest.read_bytes():
        raise ValueError("Unexpected Group 434 inputs")
    for line in manifest.read_text().splitlines():
        expected,name = line.split()
        digest = hashlib.sha256()
        with (source/name).open("rb") as stream:
            for block in iter(lambda:stream.read(1<<20),b""):
                digest.update(block)
        if digest.hexdigest()!=expected:
            raise ValueError("Changed input "+name)
    stage(root,source)
    for level in LEVELS:
        uniform_files(root/f"ic{level}",reader_fields(zero))
    report = check(root,zero=zero)
    if report["bytes_written"]!=storage():
        raise ValueError("Unexpected staging size")
    return report


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path,nargs="?")
    parser.add_argument("--source",type=Path)
    parser.add_argument("--zero",action="store_true")
    args = parser.parse_args()
    if args.root is None:
        if args.source:
            parser.error("Missing new run directory")
        print(json.dumps(dict(bytes_per_run=storage(),passive_fractions=reader_fields(args.zero))))
    elif args.source:
        print(json.dumps(prepare(args.root,args.source,zero=args.zero),indent=2))
    else:
        print(json.dumps(check(args.root,zero=args.zero),indent=2))
        verify((args.root/"run.log").read_text(),enriched=True)
