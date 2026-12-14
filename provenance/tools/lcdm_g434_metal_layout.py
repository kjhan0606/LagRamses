"""Isolate the Group 434 zoom mask from the chemistry block in a fresh run."""
from pathlib import Path
import re
import sys

LEVELS = range(8, 13)
FIELDS = ("refmap", "deltab", "velbx", "velby", "velbz", "poscx", "poscy",
          "poscz", "velcx", "velcy", "velcz", "pvar_00001")


def stage(root, source):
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


def verify(log):
    for pattern in (r"nvar=\s*18\)", r"\bimetal\s*=\s*6\b", r"\bichem\s*=\s*7\b"):
        if not re.search(pattern,log):
            raise ValueError("Unexpected solver field layout")
    for level in LEVELS:
        base = f"ic{level}/ic_pvar_"
        loaded = re.findall(r"Reading file "+base+r"(\d+)", log)
        if (set(loaded)!={"00013"} or log.count("File "+base+"00001 not found")!=len(loaded)
                or "File "+base+"00013 not found" in log):
            raise ValueError(f"Invalid mask or metal reads at L{level}")
    print("Verified metal slot 6, element block starting at 7 and mask reads in slot 18")


if __name__=="__main__":
    root = Path(sys.argv[1])
    if len(sys.argv)==3:
        stage(root,Path(sys.argv[2]))
    else:
        verify((root/"run.log").read_text())
