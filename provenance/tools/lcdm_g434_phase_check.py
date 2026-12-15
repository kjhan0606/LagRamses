"""Compare the Group 434 GRAFIC phase-space multiset before and after exchange."""
import re

PREFIX = "RAR_G434_PHASE_V1"
PRIMES = (2147483647, 2147483629)


def signatures(log, ranks):
    """Rank order and particle order can differ. Preserve each phase-space tuple."""
    rows = {"loaded":{}, "exchanged":{}}
    for line in log.splitlines():
        if PREFIX not in line:
            continue
        match = re.fullmatch(PREFIX+r" (loaded|exchanged) (\d+) (\d+) (\d+) (\d+) (\d+)",line.strip())
        if not match:
            raise ValueError("Malformed phase-space diagnostic")
        stage = match[1]
        rank,count,invalid,a,b = map(int,match.groups()[1:])
        if rank not in ranks or rank in rows[stage] or invalid:
            raise ValueError("Invalid rank, duplicate or unphysical particle")
        if a>count*(PRIMES[0]-1) or b>count*(PRIMES[1]-1):
            raise ValueError("Signature sum exceeds possible range")
        rows[stage][rank] = (count,a,b)
    totals = {}
    for stage, entries in rows.items():
        if entries.keys()!=ranks.keys():
            raise ValueError("Missing phase-space diagnostic")
        totals[stage] = [sum(column) for column in zip(*entries.values())]
    if {k:v[0] for k,v in rows["exchanged"].items()}!=ranks:
        raise ValueError("Post-exchange particle census mismatch")
    if totals["loaded"]!=totals["exchanged"]:
        raise ValueError("Particle data changed during redistribution")
    return totals["loaded"]


def compare(fixed,adaptive):
    if fixed!=adaptive:
        raise ValueError("Fixed and adaptive particle tuples differ")
    return fixed


def verify_patch(root,patch):
    """Reverse exactly the reviewed diagnostic patch on a private copy."""
    import hashlib
    from pathlib import Path
    import subprocess
    import tempfile
    name = "patch/lagRamses/init_part.f90"
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp)/name
        target.parent.mkdir(parents=True)
        target.write_bytes((root/name).read_bytes())
        subprocess.run(["git","apply","--reverse",str(patch.resolve())],cwd=tmp,check=True)
        if hashlib.sha256(target.read_bytes()).hexdigest()!="c60bf2fbf4f6ec3912e99c9d8b9158e0c46faa0a2854a6f8aad4d312db65169d":
            raise ValueError("Unexpected GRAFIC source beyond diagnostic patch")
