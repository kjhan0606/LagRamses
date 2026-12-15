"""First coarse update with real Group 434 initial conditions and live stellar sources."""
import gzip
import json
import math
import re
import sys
from pathlib import Path

from lcdm_g434_metal_layout import stage, uniform_files, verify
from lcdm_g434_density_floor_summary import thermal_budget
from lcdm_g434_startup_audit import step
from lcdm_g434_metal_pair import clocks

archive = Path(__file__).resolve().parents[1]/"results"
control = archive/"g434_cool13_1752272/adaptive"
pilot = archive/"g434_popiii_steps_1752410/allow"


def deck():
    text = (control/"effective.nml").read_text()
    channels, = re.findall(r"(?ims)^&stellar_enrichment_params\b.*?^/",(pilot/"effective.nml").read_text())
    text,n = re.subn(r"(?ims)^&stellar_enrichment_params\b.*?^/",lambda _:channels,text)
    if n != 1:
        raise ValueError("Missing channel declaration")
    changes = {
        "unused_adiabatic_yields.dat":"../ssp/legacy_yield_table_parser_only.asc",
        "  eps_star=0.0\n":"""  eps_star=0.01
  n_star=1.0
  del_star=200.
  m_star=0.1
  f_w=0.
  sf_virial=.false.
  sf_birth_properties=.false.
  delayed_cooling=.false.
  T2_star=0.
  jeans_ncells=0.
""",
        "  ivar_refine=18\n":"""  ivar_refine=18
  rar_adaptive_birth=.true.
  rar_birth_level=12
  rar_birth_cut=0.5
"""}
    for key,value in changes.items():
        if text.count(key)!=1:
            raise ValueError(key)
        text=text.replace(key,value)
    return text


def inventories(log):
    parts=re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(before_cooling|after_cooling)\s+",log)
    if parts[1::2]!=["before_cooling","after_cooling"]:
        raise ValueError("Missing cooling boundary")
    return [list(map(float,s.split()[:33])) for s in parts[2::2]]


def thermal_difference(calls,reference):
    """Only reduced energies admit roundoff. Preserve zeros and all call metadata."""
    energies={"heating_rhs_code","cooling_rhs_code","committed_energy_code"}
    maximum=0.
    for i,(row,ref) in enumerate(zip(calls,reference,strict=True)):
        if row.keys()!=ref.keys() or not energies<=row.keys():
            raise ValueError("Thermal schema changed")
        for key,x in row.items():
            y=ref[key]
            if x==y:
                continue
            if key not in energies or not math.isclose(x,y,rel_tol=1e-12,abs_tol=0.):
                raise ValueError(f"Thermal call {i} {key} changed from {y} to {x}")
            maximum=max(maximum,abs(x-y)/abs(y))
    return maximum


def audit():
    log=Path("run.log").read_text()
    old=gzip.decompress((control/"run.log.gz").read_bytes()).decode()
    mask,=re.findall(r"RAR_BIRTH_MASK slot=18 min_level=\s*(\d+)\s+cut=\s*(\S+)",log)
    if mask[0]!="12" or float(mask[1])!=.5 or "RAR_STELLAR_BIRTH_V1" in log or "RAR_STELLAR_COMMIT_V1" in log:
        raise ValueError("Unexpected selection or stars at startup, inspect ledger")
    verify(log,primordial=True,zero_metal=True)
    current=step(log,cooling=True,stellar=True)
    if current!=step(old,cooling=True) or clocks(log)!=clocks(old):
        raise ValueError("Initial step changed")
    budget=thermal_budget(log)
    if not budget or budget["nonfinite_updates"]:
        raise ValueError("Cooling changed")
    difference=thermal_difference(budget["calls"],thermal_budget(old)["calls"])
    rows=inventories(log)
    for row,ref in zip(rows,inventories(old),strict=True):
        if len(row)!=33 or row[8]!=0 or row[22]!=75559226:
            raise ValueError("Unexpected Z or particle inventory")
        for j,(x,y) in enumerate(zip(row,ref,strict=True)):
            if j!=8 and not math.isclose(x,y,rel_tol=1e-11,abs_tol=1.e-18):
                raise ValueError(f"Inventory slot {j} changed from {y} to {x}")
    Path("audit.json").write_text(json.dumps(dict(step=current,control=1752272,
        thermal=budget,max_relative_thermal_difference=difference,inventory=rows,births=0),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    if sys.argv[1]=="stage":
        stage(Path.cwd(),Path(sys.argv[2]))
        for level in range(8,13):
            folder=Path(f"ic{level}")
            fields={1:0.,2:.76,3:.24}
            uniform_files(folder,fields)
            uniform_files(folder,fields,check=True)
        Path("effective.nml").write_text(deck())
    elif sys.argv[1]=="audit":
        audit()
    else:
        raise ValueError("Unknown action")
