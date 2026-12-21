"""Isolate the Group 434 zoom mask from the chemistry block in a fresh run."""
from pathlib import Path
import json
import re
import struct

LEVELS = range(8, 13)
FIELDS = ("refmap", "deltab", "velbx", "velby", "velbz", "poscx", "poscy",
          "poscz", "velcx", "velcy", "velcz", "pvar_00001")


def primordial_files(folder):
    uniform_files(folder, {2:.76,3:.24})


def uniform_files(folder, fractions, *, check=False):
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
    for slot, fraction in fractions.items():
        plane = marker + struct.pack("<f",fraction)*(nx*ny) + marker
        path = folder/f"ic_pvar_{slot:05d}"
        if check:
            with path.open("rb") as stream:
                if (stream.read(56)!=header or any(stream.read(len(plane))!=plane for _ in range(nz))
                        or stream.read(1)):
                    raise ValueError(f"Incorrect composition field {path}")
            continue
        with path.open("xb") as out:
            out.write(header)
            for _ in range(nz):
                out.write(plane)


def stage(root, source, primordial=False, *, levels=LEVELS, mask_dir=None):
    # selected_inputs.sha256 has already been checked against the initial fields.
    rows = [line.split() for line in (root/"selected_inputs.sha256").read_text().splitlines()]
    manifest = {path:digest for digest,path in rows}
    expected = {f"ics/level_{level:03d}/ic_{field}" for level in levels for field in FIELDS}
    if set(manifest) != expected or len(rows) != len(expected):
        raise ValueError("Unexpected initial field list")
    for level in levels:
        prefix = f"ics/level_{level:03d}/ic_"
        if manifest[prefix+"pvar_00001"] != manifest[prefix+"refmap"]:
            raise ValueError("First passive field is not a copy of the mask")
    for level in levels:
        dest = root/f"ic{level}"
        dest.mkdir()
        for field in FIELDS:
            original = source/f"ics/level_{level:03d}/ic_{field}"
            if not original.is_file():
                raise FileNotFoundError(original)
            if mask_dir is not None and field in ("refmap","pvar_00001"):
                original = mask_dir/f"mask_{level:03}"
            name = "pvar_00013" if field=="pvar_00001" else field
            (dest/f"ic_{name}").symlink_to(original.resolve(strict=True))
        if primordial:
            primordial_files(dest)


def scalar_layout(text, *, primordial=False):
    """Pinned 3D NENER=0, NVAR=18 GRAFIC reader, one assignment per line."""
    params = {}
    for line in text.lower().splitlines():
        line = line.partition("!")[0].strip()
        if not line or line == "/" or re.fullmatch(r"&\w+",line):
            continue
        match = re.fullmatch(r"(\w+(?:\(\d+\))?)\s*=\s*(.+)",line)
        if not match or match[1] in params or "=" in match[2]:
            raise ValueError("Unexpected Group 434 namelist assignment: "+line)
        params[match[1]] = match[2]

    def enabled(key):
        # Defaults for delayed cooling and virial SF in d6a7f13.
        default = ".false." if key in ("delayed_cooling","sf_virial") else None
        value = params.get(key,default)
        if value not in (".false.",".true."):
            raise ValueError("Missing or invalid switch "+key)
        return value == ".true."

    if (enabled("rt") or params.get("radiation_transport") != "'none'" or enabled("dust_mass_enabled")
            or enabled("use_sgs") or enabled("mhd_enabled") or enabled("cr_enabled")):
        raise ValueError("Unsupported additional fields in Group 434 layout")
    metal = enabled("metal")
    first = 6 + int(metal) + int(enabled("delayed_cooling")) + int(enabled("sf_virial"))
    mask = 18 if metal else 6
    if (metal and first+10 >= mask) or (not metal and first != mask):
        raise ValueError("Zoom mask overlaps a reserved field or element slot")
    if primordial and not metal:
        raise ValueError("Primordial H and He need the metal layout")
    if not enabled("ic_refmap_fixed") or params.get("ivar_refine") != "0":
        raise ValueError("Expected fixed GRAFIC refinement without active tracer selection")
    if (params.get("t_star") != "0.0" or params.get("eps_star") != "0.0" or enabled("sink")
            or params.get("feedback_mode") != "'legacy'"):
        raise ValueError("Fixed reader has no spatial selection for stellar or sink sources")
    return dict(nvar=18, mask_slot=mask, metal_slot=6 if metal else None,
                reserved_elements=list(range(first,first+11)) if metal else [],
                primordial_slots=[first,first+1] if primordial else [],
                active_tracer_selection=False, stellar_enrichment=False)


def preflight(root, primordial=False):
    layout = scalar_layout((root/"effective.nml").read_text(),primordial=primordial)
    mask = layout["mask_slot"] - 5
    expected = {f"ic_pvar_{slot:05d}" for slot in [mask]+[x-5 for x in layout["primordial_slots"]]}
    for level in LEVELS:
        folder = root/f"ic{level}"
        actual = {p.name for p in folder.glob("ic_pvar_*")}
        if actual != expected or not all((folder/name).is_file() for name in expected):
            raise ValueError(f"Unexpected passive files at L{level}")
        # stage() checked that the original pvar and refmap digests match.
        if mask==13 and not (folder/"ic_pvar_00013").samefile(
                (folder/"ic_refmap").resolve().with_name("ic_pvar_00001")):
            raise ValueError("Unexpected passive mask source")
    return layout


def verify(log, primordial=False, *, metal=True, enriched=False, zero_metal=False, levels=LEVELS):
    """Match all passive reads and defaults to the fixed z99 mesh of job 1746923."""
    if primordial and not metal:
        raise ValueError("Primordial fields require the metal layout")
    for pattern,expected in ((r"nvar=\s*(\d+)\)",["18"]),
                             (r"\bimetal\s*=\s*(\d+)\b",["6"] if metal else []),
                             (r"\bichem\s*=\s*(\d+)\b",["7" if metal else "6"])):
        if re.findall(pattern,log)!=expected:
            raise ValueError("Unexpected solver field layout")
    reads = {2,3,13} if primordial else ({13} if metal else {1})
    if zero_metal:
        if not primordial or enriched:
            raise ValueError('Zero metal requires primordial H/He')
        reads.add(1)
    if enriched:
        if not metal or primordial:
            raise ValueError("Inconsistent pre-enriched layout")
        reads = {1,2,3,6,13}
    events = iter(line.strip() for line in log.splitlines() if "ic_pvar_" in line)
    for finest in levels:
        for level in range(finest,7,-1):
            for slot in range(1,14):
                path = f"ic{level}/ic_pvar_{slot:05d}"
                expected = "Reading file "+path if slot in reads else "File "+path+" not found"
                actual = next(events,None)
                if actual!=expected:
                    raise ValueError(f"During refinement to L{finest} expected {expected}, got {actual}")
    if next(events,None) is not None:
        raise ValueError("Unexpected extra passive field event")
    passes = sum(l-7 for l in levels)
    print(f"Verified {passes} passes and {13*passes} passive field events. Mask slot",18 if metal else 6,
          "primordial H and He",primordial,"pre-enriched",enriched)


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("root",type=Path)
    parser.add_argument("source",type=Path,nargs="?")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--primordial",action="store_true")
    mode.add_argument("--control",action="store_true")
    parser.add_argument("--preflight",action="store_true")
    args = parser.parse_args()
    if args.preflight:
        if args.source is not None or args.control:
            parser.error("Preflight reads the staged run directory only")
        print(json.dumps(preflight(args.root,args.primordial),indent=2))
    elif args.source is not None:
        if args.control:
            parser.error("Control uses the original IC directories")
        stage(args.root,args.source,args.primordial)
    else:
        verify((args.root/"run.log").read_text(),args.primordial,metal=not args.control)
