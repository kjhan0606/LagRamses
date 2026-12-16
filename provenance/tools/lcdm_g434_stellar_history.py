"""Pre-collapse Group 434 evolution. Audit synchronized inventories, not mixed-time leaves."""
from pathlib import Path
import json
import math
import re

from lcdm_g434_density_floor_summary import parse_record, thermal_budget
from lcdm_g434_metal_pair import base_energy_check, clocks
from lcdm_g434_stellar_start import deck, verify, thermal_difference

PHASES=("before_stellar_transport","after_stellar_transport","before_cooling","after_cooling")
HUBBLE_SECONDS=3.08e24/(67.36000061035156*1.e5)


def census(log,count,*,expected_particles=75559226):
    chunks=re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+",log)
    if chunks[1::2]!=list(PHASES)*count:
        raise ValueError("Missing or reordered source boundary")
    rows=[]
    for i,text in enumerate(chunks[2::2]):
        r=list(map(float,text.split()[:33]))
        if len(r)!=33 or not all(map(math.isfinite,r)) or r[0]!=i//4 or r[2]!=18:
            raise ValueError("Bad source header or inventory")
        if (r[22]!=expected_particles or any(r[24:29]+r[30:]) or r[29]<0
                or not math.isclose(r[23],1-.04930169880390167/.3149999976158142,rel_tol=1e-8)):
            raise ValueError("DM mass, count, linked list or unexpected family")
        if r[8]!=0 or any(r[11:20]) or not 0<r[20]<r[3] or r[7]<=0:
            raise ValueError("Unexpected enrichment, mask or energy")
        if i%4 and (r[:3]!=rows[-1][:3] or r[21:]!=rows[-1][21:]):
            raise ValueError("Particle census changed across base sources")
        rows.append(r)
    return [rows[i:i+4] for i in range(0,len(rows),4)]


def interval(calls,records,ticks,start_a,*,finest=12):
    """Consume postorder calls with an optional child pair at the finest IC level."""
    pos=nt=0
    previous=None
    live={}
    if len(calls)!=len(records):
        raise ValueError("Missing clock")

    def visit(level):
        nonlocal pos, nt, previous, start_a
        if pos>=len(calls) or calls[pos]["level"]<level:
            raise ValueError("Missing subcycle")
        children=[]
        if level<finest or (level==finest and calls[pos]["level"]==finest+1):
            children=[visit(level+1) for _ in range(1 if level==8 else 2)]
        if pos>=len(calls):
            raise ValueError("Missing parent")
        c,r=calls[pos],records[pos]
        pos+=1
        end,dt,sec=r["end"],r["dt"],r["seconds"]
        if (c["level"]!=level or r["level"]!=level or end!=c["time_code"] or dt<=0
                or not 0<sec<r["endpoint_seconds"]
                or not math.isclose(r["endpoint_seconds"],dt*c["aexp"]**2*HUBBLE_SECONDS,rel_tol=1e-12)):
            raise ValueError("Clock and thermal call differ")
        if children:
            if (end!=children[-1]["end"] or c["aexp"]!=start_a or any(
                    not math.isclose(r[key],math.fsum(v[key] for v in children),rel_tol=1e-11)
                    for key in ("dt","seconds"))):
                raise ValueError("Parent duration differs from child sum")
        else:
            if nt>=len(ticks)-1:
                raise ValueError("Missing fine tick")
            t=ticks[nt]
            if (float(f"{dt:.3E}")!=float(t[2]) or float(f"{end-dt:.5E}")!=float(t[1])
                    or (previous is not None and abs(end-dt-previous)>1e-12)
                    or sec<=dt*HUBBLE_SECONDS*start_a**2):
                raise ValueError("Incorrect fine interval")
            nt+=1
            start_a=c["aexp"]
            previous=end
            live.clear()
        live[level]=c["leaf_updates"]
        return r

    root=visit(8)
    if pos!=len(calls) or nt+1!=len(ticks) or float(f'{root["end"]:.5E}')!=float(ticks[-1][1]):
        raise ValueError("Unsynchronized endpoint")
    # Only the final descent is simultaneous. Earlier L13 patches may be gone.
    cells=8**8
    for level in range(8,max(live)+1):
        if not 0<live[level]<=cells:
            raise ValueError("Invalid synchronized leaf count")
        cells=8*(cells-live[level])
    if cells:
        raise ValueError("Incomplete volume")
    return live


def balance(block,calls,live,initial):
    # Before set_uold the coarsest gas is still at the old epoch.
    # Measure conserved gas scalars only after the coarsest flux update.
    _,post,before,after=block
    if (post[3]!=before[3] or post[8:]!=before[8:] or before[:7]!=after[:7]
            or before[8:]!=after[8:] or after[21]!=sum(live.values())):
        raise ValueError("Source altered conserved fields or wrong mesh")
    drift={}
    for name,index in (("gas",3),("H",9),("He",10),("mask",20),("DM",23)):
        drift[name]=after[index]/initial[index]-1
        if abs(drift[name])>1.e-8:
            raise ValueError(f"{name} relative drift {drift[name]}")
    state=dict(step=int(after[0]),aexp=after[1],leaf_count=int(after[21]),
               base_cooling_total_energy_change_code=after[7]-before[7],
               total_energy_before_code=before[7],total_energy_after_code=after[7])
    return dict(step=int(after[0]),aexp=after[1],redshift=1/after[1]-1,leaf_counts=live,
                relative_drift=drift,gas=after[3],DM=after[23],ancestor_visits=int(after[29]),
                energy=base_energy_check(state,calls,live[8]))


def history(log,reference,count=3,*,allow_l13=False,finest=12,expected_particles=75559226):
    if finest not in (11,12) or (finest!=12 and reference is not None):
        raise ValueError("Unsupported IC depth or startup reference")
    if (re.search(r"ERROR:|FATAL:|Aborting|GRID_CAPACITY_FIXED|GRID_GROW|failed to converge|"
                  r"Too many iterations in solve_cooling|\*\*\* DIAG|\b(?:nan|inf(?:inity)?)\b|"
                  r"RAR_STELLAR_(?:BIRTH|COMMIT)_V1|Some grid are outside",log,re.I)
            or log.count("Run completed")!=1):
        raise ValueError("Incomplete run, solver failure or first birth requires review")
    for token in ("IC/namelist omega_b consistent","FFTW3 CPU direct Poisson solver enabled",
                  "FFT direct solve DONE","Computing cooling model"):
        if token not in log:
            raise ValueError(token)
    mask,=re.findall(r"RAR_BIRTH_MASK slot=18 min_level=\s*(\d+)\s+cut=\s*(\S+)",log)
    if mask[0]!=str(finest) or float(mask[1])!=.5:
        raise ValueError("Changed mask")
    import contextlib
    import sys
    with contextlib.redirect_stdout(sys.stderr):
        verify(log,primordial=True,zero_metal=True,levels=range(8,finest+1))
    checks=[line for line in log.splitlines() if "NaN_CHK" in line]
    if len(checks)<9*(count+1) or any(re.findall(r"=\s*(\S+)",x)!=["0"]*3 for x in checks):
        raise ValueError("NaN checks incomplete or failed")
    ticks=clocks(log)
    main=re.findall(r"Main step=\s*(\d+) mcons=\s*(\S+) econs=\s*(\S+) epot=\s*(\S+) ekin=\s*(\S+) eint=\s*(\S+)",log)
    if ([int(x[0]) for x in main]!=list(range(1,count+1))
            or any(not all(map(math.isfinite,map(float,x))) or float(x[-1])<=0 for x in main)):
        raise ValueError("Unexpected time evolution")
    budget=thermal_budget(log,levels=range(8,finest+1+int(allow_l13)))
    records=[parse_record(line,("level",),("end","dt","seconds","endpoint_seconds"))
             for line in log.splitlines() if line.lstrip().startswith("[RAR_FRW_CLOCK]")]
    if not budget or budget["nonfinite_updates"] or len(budget["calls"])!=len(records):
        raise ValueError("Thermal history missing or changed refinement regime")
    blocks=census(log,count,expected_particles=expected_particles)
    if reference is not None:
        thermal_difference(budget["calls"][:16],reference["thermal"]["calls"])
        if blocks[0][2:]!=reference["inventory"]:
            raise ValueError("First coarse update differs from the verified startup")
    ends=[i+1 for i,c in enumerate(budget["calls"]) if c["level"]==8]
    if len(ends)!=count or ends[-1]!=len(records):
        raise ValueError("Missing or trailing thermal calls")
    steps=[]
    tick=0
    for k,block in enumerate(blocks):
        group=slice(ends[k-1] if k else 0,ends[k])
        calls=budget["calls"][group]
        if any(c["step"]!=k for c in calls):
            raise ValueError("Wrong thermal epoch")
        stop=tick+2**(finest-9)+sum(c["level"]==finest+1 for c in calls)//2
        live=interval(calls,records[group],ticks[tick:stop+1],steps[-1]["aexp"] if k else .01*(1-1.e-7),finest=finest)
        tick=stop
        steps.append(balance(block,calls,live,blocks[0][-1]))
    if tick+1!=len(ticks):
        raise ValueError("Trailing fine ticks")
    return dict(steps=steps,main=main,thermal=budget,proper_Myr=math.fsum(
        x["seconds"] for x in records if x["level"]==8)/(365.25*86400*1.e6))


if __name__=="__main__":
    import sys
    if Path("effective.nml").read_text()!=deck().replace("nstepmax=0","nstepmax=3"):
        raise ValueError("Changed three-step inputs")
    report=history(Path("run.log").read_text(),json.loads(Path(sys.argv[1]).read_text()))
    Path("audit.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
