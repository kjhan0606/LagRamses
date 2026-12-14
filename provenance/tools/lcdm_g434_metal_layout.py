"""Isolate the Group 434 zoom mask from the chemistry block in a fresh run."""
from pathlib import Path
import re
import sys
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


def verify(log, primordial=False):
    for pattern in (r"nvar=\s*18\)", r"\bimetal\s*=\s*6\b", r"\bichem\s*=\s*7\b"):
        if not re.search(pattern,log):
            raise ValueError("Unexpected solver field layout")
    for level in LEVELS:
        base = f"ic{level}/ic_pvar_"
        loaded = re.findall(r"Reading file "+base+r"(\d+)", log)
        expected = ["00002","00003","00013"] if primordial else ["00013"]
        passes = log.count("File "+base+"00001 not found")
        if (not passes or loaded!=expected*passes
                or any("File "+base+slot+" not found" in log for slot in expected)):
            raise ValueError(f"Invalid mask or metal reads at L{level}")
    print("Verified metal slot 6, element block starting at 7 and mask reads in slot 18")


if __name__=="__main__":
    primordial = "--primordial" in sys.argv
    if primordial:
        sys.argv.remove("--primordial")
    root = Path(sys.argv[1])
    if len(sys.argv)==3:
        stage(root,Path(sys.argv[2]),primordial)
    else:
        verify((root/"run.log").read_text(),primordial)
