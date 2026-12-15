"""Group 434 adiabatic first-step checks. No assumption about L13 occupancy."""
import json
import math
from pathlib import Path
import re
import sys

from lcdm_g434_adaptive_start import census, check_stage, compare_start, prepare
from lcdm_g434_density_floor_summary import summarize
from lcdm_g434_headers import check
from lcdm_g434_phase_check import signatures, compare as compare_phase
from lcdm_g434_metal_layout import verify
from lcdm_g434_reader_check import compare


def step(log, *, cooling=False, stellar=False):
    if ("[RAR_COOLING_LEVEL]" in log)!=cooling:
        raise ValueError("Unexpected cooling mode")
    for token in ("Run completed","IC/namelist omega_b consistent",
                  "FFTW3 CPU direct Poisson solver enabled","FFT direct solve DONE"):
        if token not in log:
            raise ValueError("Missing "+token)
    if log.count("RAR_BIRTH_MASK")!=int(stellar):
        raise ValueError("Unexpected stellar mask count")
    error = re.search(r"ERROR:|FATAL:|Aborting|GRID_CAPACITY_FIXED|GRID_GROW|failed to converge|"
                      r"NaN/Inf detected|NaN detected|Floating point exception|segmentation fault|"
                      r"Some grid are outside|Too many iterations in solve_cooling|\*\*\* DIAG|\b(?:nan|inf(?:inity)?)\b",log,re.I)
    if error:
        raise ValueError("Invalid solver log: "+error[0])
    checks = [line for line in log.splitlines() if "NaN_CHK" in line]
    if not checks or any(re.findall(r"=\s*(\S+)",line)!=["0"]*3 for line in checks):
        raise ValueError("Missing or failed NaN checks")
    records = re.findall(r"Main step=\s*(\d+) mcons=\s*(\S+) econs=\s*(\S+) epot=\s*(\S+) ekin=\s*(\S+) eint=\s*(\S+)",log)
    if len(records)!=1 or records[0][0]!="1" or log.count("Main step=")!=1:
        raise ValueError("Expected one main step")
    values = [float(x) for x in records[0][1:]]
    if not all(map(math.isfinite,values)) or values[3]<0 or values[4]<=0:
        raise ValueError("Invalid energies")
    clocks = re.findall(r"Fine step=\s*(\d+) t=\s*(\S+) dt=\s*(\S+) a=\s*(\S+)",log)
    if len(clocks)<2 or len(clocks)!=log.count("Fine step="):
        raise ValueError("Missing clocks")
    last = 0.
    for i,(n,t,dt,a) in enumerate(clocks):
        if (int(n)!=i or not all(math.isfinite(float(x)) for x in (t,dt,a)) or
                float(dt)<=0 or float(a)<=last):
            raise ValueError("Invalid fine clock")
        last = float(a)
    grid = [(int(l),int(n)) for l,n in re.findall(
        r"Level\s+(\d+) has\s+(\d+) grids",log.partition("Starting time integration")[2]) if int(l)>=8]
    if [l for l,n in grid] not in (list(range(8,13)),list(range(8,14))) or grid[0][1]!=8**7:
        raise ValueError("Unexpected final mesh")
    if any(n<=0 or n>8*m for (_,m),(_,n) in zip(grid,grid[1:])):
        raise ValueError("Impossible final oct count")
    return dict(main=dict(zip(("mcons","econs","epot","ekin","eint"),values)),
                final_grids=dict(grid),final_a=last,fine_clock_records=len(clocks),
                l13_grids=dict(grid).get(13,0),nan_checks=len(checks))


def audit(folder, *, cooling_reference=None):
    if any(folder.glob("output_*")) or any(folder.glob("backup_*")):
        raise ValueError("Unexpected RAMSES dump")
    log = (folder/"run.log").read_text()
    result = step(log, cooling=cooling_reference is not None)
    verify(log,primordial=True)
    initial = census(log)
    phase = signatures(log,initial["particles_by_rank"])
    density = summarize(log,expected_redshift=99)
    checked = compare(json.loads((folder/"geometry_z99.json").read_text()),density,
                      initial["particles_by_ic_level"])
    if any(row["active_floored"] for row in density["levels"]):
        raise ValueError("Unexpected initialization floor")
    if cooling_reference is not None:
        if (folder.name!="adaptive" or "IC refinement map fixed:" in log or
                "[RAR_AMR_MAP] source=density " not in log.partition("Starting time integration")[2]):
            raise ValueError("Cooling pilot requires adaptive density flags")
        compare_phase(cooling_reference["phase"],phase)
        if json.loads(json.dumps(initial))!=cooling_reference["initial"] or checked!=cooling_reference["density"]:
            raise ValueError("Cooling changed the IC census or density")
    elif folder.name=="fixed":
        if "IC refinement map fixed:" not in log or "source=density " in log:
            raise ValueError("Expected fixed support")
    else:
        compare_start((folder.parent/"fixed/run.log").read_text(),log)
        compare_phase(json.loads((folder.parent/"fixed/audit.json").read_text())["phase"],phase)
    return dict(initial=initial,step=result,density=checked,phase=phase)


if __name__=="__main__":
    action, raw = sys.argv[1:]
    root, source = Path.cwd(), Path(raw)
    if action=="prepare":
        prepare(root,source)
    elif action=="header":
        check_stage(root,root.name,source)
        report = check(root,metal=True,primordial=True,startup_l13=True)
        (root/"header.json").write_text(json.dumps(report,indent=2))
    elif action=="audit":
        (root/"audit.json").write_text(json.dumps(audit(root),allow_nan=False,indent=2))
    else:
        raise ValueError(action)
