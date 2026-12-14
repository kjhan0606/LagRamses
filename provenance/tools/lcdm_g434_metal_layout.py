"""Isolate the Group 434 zoom mask from the chemistry block in a fresh run."""
from pathlib import Path
import re
import struct

LEVELS = range(8, 13)
FIELDS = ("refmap", "deltab", "velbx", "velby", "velbz", "poscx", "poscy",
          "poscz", "velcx", "velcy", "velcz", "pvar_00001")


def primordial_files(folder):
    """Copy the verified mask geometry, replacing its planes by uniform mass fractions."""
    template = folder/"ic_refmap"
    with template.open("rb") as stream:
        header = stream.read(56)
    if (len(header)!=56 or header[:4]!=struct.pack("<i",48) or header[-4:]!=header[:4]):
        raise ValueError("Expected extended little-endian GRAFIC header")
    nx,ny,nz = struct.unpack_from("<3i",header,4)
    size = 4*nx*ny
    if min(nx,ny,nz)<=0 or size>2**31-1 or template.stat().st_size!=56+nz*(size+8):
        raise ValueError("Unexpected GRAFIC geometry")
    marker = struct.pack("<i",size)
    for slot, fraction in ((2,.76),(3,.24)):
        plane = marker + struct.pack("<f",fraction)*(nx*ny) + marker
        with (folder/f"ic_pvar_{slot:05d}").open("xb") as out:
            out.write(header)
            for _ in range(nz):
                out.write(plane)


def stage(root, source, primordial=False):
    # selected_inputs.sha256 has already been checked against all 60 files.
    rows = [line.split() for line in (root/"selected_inputs.sha256").read_text().splitlines()]
    manifest = {path:digest for digest,path in rows}
    expected = {f"ics/level_{level:03d}/ic_{field}" for level in LEVELS for field in FIELDS}
    if set(manifest) != expected or len(rows) != len(expected):
        raise ValueError("Unexpected initial field list")
    for level in LEVELS:
        prefix = f"ics/level_{level:03d}/ic_"
        if manifest[prefix+"pvar_00001"] != manifest[prefix+"refmap"]:
            raise ValueError("First passive field is not a copy of the mask")
    for level in LEVELS:
        dest = root/f"ic{level}"
        dest.mkdir()
        for field in FIELDS:
            original = source/f"ics/level_{level:03d}/ic_{field}"
            if not original.is_file():
                raise FileNotFoundError(original)
            name = "pvar_00013" if field=="pvar_00001" else field
            (dest/f"ic_{name}").symlink_to(original.resolve(strict=True))
        if primordial:
            primordial_files(dest)


def verify(log, primordial=False, *, metal=True):
    """Match all passive reads and defaults to the fixed z99 mesh of job 1746923."""
    if primordial and not metal:
        raise ValueError("Primordial fields require the metal layout")
    for pattern,expected in ((r"nvar=\s*(\d+)\)",["18"]),
                             (r"\bimetal\s*=\s*(\d+)\b",["6"] if metal else []),
                             (r"\bichem\s*=\s*(\d+)\b",["7" if metal else "6"])):
        if re.findall(pattern,log)!=expected:
            raise ValueError("Unexpected solver field layout")
    reads = {2,3,13} if primordial else ({13} if metal else {1})
    events = iter(line.strip() for line in log.splitlines() if "ic_pvar_" in line)
    for finest in LEVELS:
        for level in range(finest,7,-1):
            for slot in range(1,14):
                path = f"ic{level}/ic_pvar_{slot:05d}"
                expected = "Reading file "+path if slot in reads else "File "+path+" not found"
                actual = next(events,None)
                if actual!=expected:
                    raise ValueError(f"During refinement to L{finest} expected {expected}, got {actual}")
    if next(events,None) is not None:
        raise ValueError("Unexpected extra passive field event")
    print("Verified 15 passes and 195 passive field events. Mask slot",18 if metal else 6,
          "primordial H and He",primordial)


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("root",type=Path)
    parser.add_argument("source",type=Path,nargs="?")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--primordial",action="store_true")
    mode.add_argument("--control",action="store_true")
    args = parser.parse_args()
    if args.source is not None:
        if args.control:
            parser.error("Control uses the original IC directories")
        stage(args.root,args.source,args.primordial)
    else:
        verify((args.root/"run.log").read_text(),args.primordial,metal=not args.control)
