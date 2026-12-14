"""Compare the adiabatic birth-capable binary with the z99 Group 434 reader."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

from lcdm_g434_metal_pair import initial_particles


def trace(log, leaves):
    fields = re.findall(r"Reading file (ic\d+/ic_(?:vel[bc]|posc)[xyz])\s*$", log, re.M)
    expected = [f"ic{level}/ic_velb{axis}" for top in range(8,13)
                for level in range(top,7,-1) for axis in "xyz"]
    expected += [f"ic{level}/ic_{field}{axis}" for level in range(8,13)
                 for field in ("posc","velc") for axis in "xyz"]
    if fields != expected:
        raise ValueError("Unexpected gas velocity or CDM displacement/velocity reads")
    grids = [(int(level),int(count)) for level,count in
             re.findall(r"Level\s+(\d+) has\s+(\d+) grids",log) if int(level)>=8]
    if [level for level,_ in grids] != list(range(8,13))*2:
        raise ValueError("Expected initial and first-step AMR counts")
    time = re.findall(r"Fine step=\s*(\d+) t=\s*(\S+) dt=\s*(\S+) a=\s*(\S+)",log)
    main = re.findall(r"Main step=\s*(\d+) mcons=\s*(\S+) econs=\s*(\S+) epot=\s*(\S+) ekin=\s*(\S+) eint=\s*(\S+)",log)
    if [int(t[0]) for t in time]!=list(range(9)) or len(main)!=1 or main[0][0]!="1":
        raise ValueError("Expected one coarse step and nine clock records")
    if any(k in log for k in ("RAR_BIRTH_MASK", "RAR_COOLING_LEVEL", "Some grid are outside initial conditions")):
        raise ValueError("Unexpected source selection, thermal activity or IC overrun")
    def entries(prefix):
        return [" ".join(line.split()) for line in log.splitlines() if line.lstrip().startswith(prefix)]
    density = entries("[RAR_IC_DENSITY]")
    details = entries("[RAR_IC_DENSITY_DETAIL]")
    maps = entries("[RAR_AMR_MAP]")
    if len(density)!=15 or len(details)!=15 or not maps:
        raise ValueError("Missing density passes or AMR history")
    return dict(initial_grids=grids[:5], final_grids=grids[5:],
                density_passes=density, density_details=details, refinement_history=maps,
                particles_by_rank=initial_particles(log,leaves),
                fine_step_t_dt_a=time, coarse_step_mcons_econs_epot_ekin_eint=main[0],
                gas_velocity_reads=45, cdm_field_reads=30)


def compare(root):
    reference = gzip.decompress((root/"reference_1746923.log.gz").read_bytes())
    if hashlib.sha256(reference).hexdigest()!="34e135b8d38d04886335e7ba52d4a96fc28e3c274877cef4e9576aec49a477f3":
        raise ValueError("Unexpected reference log")
    prior = json.loads((root/"reference_density.json").read_text())
    now = json.loads((root/"reader_density_check.json").read_text())
    def leaves(report):
        return sum(row["leaves"] for row in report["levels"])
    before = trace(reference.decode(),leaves(prior))
    after = trace((root/"run.log").read_text(),leaves(now))
    changed = [name for name in before if before[name]!=after[name]]
    if prior["levels"]!=now["levels"]:
        changed.append("density_and_leaves")
    return dict(reference_job=1746923,reference=before,current=after,changed=changed,
                matches_printed_diagnostics=not changed,
                scope="Aggregate diagnostics at log precision. No pointwise phase-space comparison.")


if __name__=="__main__":
    result=compare(Path(sys.argv[1]))
    print(json.dumps(result,indent=2,allow_nan=False))
    if result["changed"]:
        raise SystemExit("Investigate changes relative to 1746923 before enabling sources")
