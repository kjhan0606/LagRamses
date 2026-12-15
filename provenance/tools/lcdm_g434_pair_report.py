"""Check matched startup records and count leaf cells from global oct totals."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys


def leaves(grids):
    g = {int(k): v for k, v in grids.items()}
    if sorted(g) not in (list(range(8, 13)), list(range(8, 14))) or min(g.values()) <= 0:
        raise ValueError("Incomplete grid census")
    counts = {k: 8*g.get(k, 0)-g.get(k+1, 0) for k in range(8, 14)}
    if min(counts.values()) < 0 or sum(n*8**(13-k) for k, n in counts.items()) != 8**13:
        raise ValueError("Invalid mesh volume")
    return counts


def paired(a, b):
    for field in ("initial", "density", "phase", "clocks", "rank_signatures"):
        if a[field] != b[field]:
            raise ValueError("Mismatch in "+field)
    left, right = (leaves(x["step"]["final_grids"]) for x in (a, b))
    return dict(initial_particles=a["initial"]["total_particles"],
                common_phase_signature=a["phase"], common_clocks=a["clocks"],
                initial_leaves=a["initial"]["particles_by_ic_level"],
                fixed_leaves=left, adaptive_leaves=right,
                adaptive_minus_fixed_leaves={k:right[k]-left[k] for k in left},
                same_printed_main_diagnostics=a["step"]["main"] == b["step"]["main"])


def read(root, mode, hashes):
    def checked(name):
        path = root/mode/name
        data = gzip.decompress(path.with_suffix(".log.gz").read_bytes()) if name=="run.log" else path.read_bytes()
        if hashlib.sha256(data).hexdigest() != hashes[mode+"/"+name]:
            raise ValueError("Artifact changed "+mode+"/"+name)
        return data.decode()
    log = checked("run.log")
    result = json.loads(checked("audit.json"))
    clocks = re.findall(r"Fine step=\s*(\d+) t=\s*(\S+) dt=\s*(\S+) a=\s*(\S+)", log)
    if (not clocks or len(clocks)!=result["step"]["fine_clock_records"] or
            float(clocks[-1][-1])!=result["step"]["final_a"]):
        raise ValueError("Clock mismatch")
    rows = sorted(line.strip() for line in log.splitlines() if "RAR_G434_PHASE_V1" in line)
    if len(rows)!=2*len(result["initial"]["particles_by_rank"]):
        raise ValueError("Missing rank signatures")
    result.update(clocks=clocks, rank_signatures=rows)
    return result


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if (root/"COMPLETE").read_text().strip()!="G434_STARTUP_COMPARE_COMPLETE":
        raise ValueError("Missing success marker")
    hashes = {name:sha for sha,name in (line.split() for line in (root/"artifacts.sha256").read_text().splitlines())}
    print(json.dumps(paired(*(read(root,k,hashes) for k in ("fixed","adaptive"))), indent=2))
