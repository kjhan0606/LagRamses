"""Prepare and compare the first pressure enforcement at a common initial epoch."""
import hashlib
import json
import math
from pathlib import Path
import re
import sys

from lcdm_g434_density_floor_summary import parse_record

CASES = ("legacy","proper")
LEVELS = (3,4,5)
NML = "cf8f2c4762d78992244e3c80237f4934a1e3e5bd652dcd9a4be3028ab3781767"
MANIFEST = "d0c573c6f4cdc206dfd14dafbbea941343e3e4ac90b917f081fd514fbd462ee0"


def prepare(root, archive, raw):
    template = (archive/"newtonian/effective.nml").read_bytes()
    manifest = (archive/"inputs.sha256").read_bytes()
    if hashlib.sha256(template).hexdigest()!=NML or hashlib.sha256(manifest).hexdigest()!=MANIFEST:
        raise ValueError("Unexpected cooling fixture")
    body = template.decode().replace(" jeans_ncells=0.", " jeans_ncells=4.")
    # At CFL 0.4 the legacy case exhausted the 500 cooling iterations
    # before its first update (1751368). Shorten both hydro steps.
    body = body.replace(" courant_factor=0.4\n"," courant_factor=0.004\n")
    if body.count(" courant_factor=0.004\n")!=1 or body.count(" jeans_ncells=4.")!=1:
        raise ValueError("Expected one positive floor")
    expected = {f"ic{k}/ic_{key}" for k in LEVELS for key in ("deltab","refmap","tempb","velbx","velby","velbz")}
    for level in LEVELS:
        (root/f"ic{level}").mkdir()
    for line in manifest.decode().splitlines():
        digest, name = line.split()
        if name not in expected:
            continue
        data = (raw/name).read_bytes()
        if hashlib.sha256(data).hexdigest()!=digest:
            raise ValueError("Changed IC "+name)
        (root/name).write_bytes(data)
        expected.remove(name)
    if expected:
        raise ValueError("Missing fields")
    for case in CASES:
        folder = root/case
        folder.mkdir()
        (folder/"effective.nml").write_text(body)


def audit(log):
    for marker in ("Run completed","IC/namelist omega_b consistent","IC refinement map fixed",
                   "FFTW3 CPU direct Poisson solver enabled","FFT direct solve DONE","eEOS polytropic floor:"):
        if marker not in log:
            raise ValueError("Missing "+marker)
    if re.search(r"Too many iterations in solve_cooling|failed to converge|NaN/Inf detected|FATAL:|ERROR:|RAR_QUMOND_EVOLVE",log,re.I):
        raise ValueError("Solver failure or composite evolution")
    conservation = [parse_record(line,("step",),("mcons","econs","epot","ekin","eint"))
                    for line in log.splitlines() if line.lstrip().startswith("Main step=")]
    if [row["step"] for row in conservation]!=[1,2] or any(row["eint"]<=0 for row in conservation):
        raise ValueError("Missing or invalid coarse-step inventory")
    result, clocks, thermal = {}, [], []
    for line in map(str.strip,log.splitlines()):
        if line.startswith("RAR_JEANS_V1"):
            tag,rank,step,level,nfloor,nmach,a,*values = line.split()
            key = int(step),int(level)
            counts = [int(nfloor),int(nmach)]
            numbers = list(map(float,values))
            if (tag!="RAR_JEANS_V1" or rank!="1" or key in result or key[1] not in LEVELS
                    or min(counts)<0 or max(counts)>8**key[1] or len(numbers)!=5
                    or not 0<float(a)<1 or not all(math.isfinite(x) and x>=-1e-14 for x in numbers)):
                raise ValueError("Invalid enforcement record")
            if (not counts[0] and any(numbers[:3])) or (not counts[1] and any(numbers[3:])):
                raise ValueError("Nonzero change without affected leaves")
            result[key] = dict(a=float(a),floor_cells=counts[0],mach_cells=counts[1],
                               floor_abs_momentum_loss=numbers[0],energy_added=numbers[1],
                               floor_kinetic_to_heat=numbers[2],mach_abs_momentum_loss=numbers[3],
                               mach_kinetic_to_heat=numbers[4])
        if line.startswith("[RAR_FRW_CLOCK]"):
            clocks.append(parse_record(line,("level",),("end","dt","seconds","endpoint_seconds")))
        if line.startswith("[RAR_COOLING_LEVEL]"):
            thermal.append(parse_record(line,("level","step","leaf_updates","nonfinite_cells"),
                                        ("aexp","time_code","committed_energy_code")))
    if not {(s,k) for s in (0,1) for k in LEVELS} <= result.keys():
        raise ValueError("Incomplete pressure history")
    if len(clocks)!=len(thermal) or not thermal:
        raise ValueError("Missing clock history")
    for clock,row in zip(clocks,thermal):
        if (clock["level"]!=row["level"] or clock["end"]!=row["time_code"] or row["nonfinite_cells"]
                or not 0<clock["seconds"]<clock["endpoint_seconds"] or clock["dt"]<=0
                or row["leaf_updates"]<=0 or (row["step"],row["level"]) not in result):
            raise ValueError("Inconsistent cooling history")
    if any(s not in (0,1,2) for s,k in result) or any(row["step"] not in (0,1) for row in thermal):
        raise ValueError("Unexpected integration length")
    for s in (0,1):
        if sorted(row["level"] for row in thermal if row["step"]==s)!=list(LEVELS):
            raise ValueError("Not one cooling visit per level per step")
    return dict(enforcement=[dict(step=s,level=k,**result[s,k]) for s,k in sorted(result)],
                cooling=thermal,clocks=clocks,coarse=conservation)


def compare(logs):
    data = {case:audit(logs[case]) for case in CASES}
    first = [[row for row in data[case]["enforcement"] if row["step"]==0] for case in CASES]
    if len({row["a"] for rows in first for row in rows})!=1 or not math.isclose(first[0][0]["a"],.02,rel_tol=1e-6):
        raise ValueError("Different initial epochs")
    fields = ("floor_cells","mach_cells","floor_abs_momentum_loss","energy_added","floor_kinetic_to_heat",
              "mach_abs_momentum_loss","mach_kinetic_to_heat")
    delta = {key:sum(row[key] for row in first[1])-sum(row[key] for row in first[0]) for key in fields}
    return dict(first_proper_minus_legacy=delta,cases=data)


if __name__=="__main__":
    if sys.argv[1]=="prepare":
        prepare(Path.cwd(),Path(sys.argv[2]),Path(sys.argv[3]))
    elif sys.argv[1]=="check":
        print(json.dumps(compare({case:Path(case,"run.log").read_text() for case in CASES}),indent=2,allow_nan=False))
    else:
        raise ValueError("Expected prepare or check")
