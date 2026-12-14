"""Compare matched z99 thermal calls and inspect stored scalar masses."""
import json
import math
from pathlib import Path
import re
import sys


def initial_particles(log, leaves):
    ranks = re.findall(r"npart=\s*(\d+)\s*/\s*(\d+)\s+for PE=\s*(\d+)",log)
    if sorted(int(r) for _,_,r in ranks)!=list(range(1,9)):
        raise ValueError("Expected one initial particle count per Grammar rank")
    if any(int(n)>int(cap) for n,cap,_ in ranks) or sum(int(n) for n,_,_ in ranks)!=leaves:
        raise ValueError("Initial particle counts disagree with capacity or AMR leaves")
    return {int(r):int(n) for n,_,r in ranks}


def inventory(log, metal, leaves, primordial=False):
    # diag_eint.f90 writes 3 header values, 18 hydro integrals and 12 counts/masses.
    pattern = r"RAR_GLOBAL_INVENTORY_V1\s*(before_cooling|after_cooling)\s+"
    parts = re.split(pattern, log)
    if parts[1::2] != ["before_cooling","after_cooling"]:
        raise ValueError("Expected one pair of base cooling inventories")
    rows = []
    for text in parts[2::2]:
        row = [float(v.replace("D","E")) for v in text.split()[:33]]
        if (len(row)!=33 or not all(map(math.isfinite,row)) or row[2]!=18
                or row[1]<=0 or row[3]<=0 or row[21]!=leaves):
            raise ValueError("Invalid AMR inventory")
        rows.append(row)
    before,after = rows
    if before[:4]!=after[:4] or before[8:21]!=after[8:21]:
        raise ValueError("Base cooling changed mass or passive scalars")
    # Fixed Group 434 mask, one CDM particle per initial leaf, unit box.
    # Each particle carries its original cell volume times the CDM fraction.
    if before[21:]!=after[21:]:
        raise ValueError("Base cooling changed the particle inventory")
    if before[22]!=leaves or any(before[24:]):
        raise ValueError("Unexpected CDM count, particle family or linked-list fault")
    expected_dm = 1. - .04930169880390167/.3149999976158142
    if not math.isclose(before[23],expected_dm,rel_tol=1e-8):
        raise ValueError("Incorrect CDM mass for Group 434")
    tracer = before[20 if metal else 8]
    if not 0 < tracer <= before[3]:
        raise ValueError("Missing or invalid zoom tracer")
    fraction = before[8]/before[3] if metal else None
    if metal and not math.isclose(fraction,1e-50,rel_tol=1e-6):
        raise ValueError("Global metal fraction inconsistent with the reader default")
    elements = [mass/before[3] for mass in before[9:20]] if metal else None
    if primordial:
        if (not metal or not math.isclose(elements[0],.76,rel_tol=1e-6)
                or not math.isclose(elements[1],.24,rel_tol=1e-6)
                or any(abs(x)>1e-40 for x in elements[2:])):
            raise ValueError("Unexpected primordial H/He or heavy element masses")
    return dict(element_fractions_slots_7_to_17=elements,primordial_checked=primordial,
                step=before[0],aexp=before[1],gas_mass_code=before[3],
                dm_count=int(before[22]),dm_mass_code=before[23],
                dm_mass_relative_error=before[23]/expected_dm-1.,
                mask_mass_code=tracer,metal_fraction=fraction,
                base_cooling_total_energy_change_code=after[7]-before[7])


def difference(control, metal):
    keys = ("step","level","aexp","time_code","leaf_updates","energy_unit_erg")
    a,b = control["budget"]["calls"],metal["budget"]["calls"]
    if (control["initial_T_over_mu_K"]!=metal["initial_T_over_mu_K"]
            or control["coarse_table_updates"]!=metal["coarse_table_updates"]
            or len(a)!=len(b) or {r["level"] for r in a}!=set(range(8,13))):
        raise ValueError("Incompatible thermal histories")
    rows = []
    for x,y in zip(a,b):
        if any(x[k]!=y[k] for k in keys) or x["nonfinite_cells"] or y["nonfinite_cells"]:
            raise ValueError("Unmatched or invalid cooling call")
        row = {k:x[k] for k in keys}
        for field in ("heating_rhs","cooling_rhs","committed_energy"):
            row[field+"_delta_erg"] = (y[field+"_code"]-x[field+"_code"])*x["energy_unit_erg"]
        row["net_source_delta_erg"] = row["heating_rhs_delta_erg"]-row["cooling_rhs_delta_erg"]
        rows.append(row)
    def totals(group):
        return {k:math.fsum(r[k] for r in group) for k in rows[0] if k.endswith("_delta_erg")}
    return dict(sign="metal enabled minus control",calls=rows,all_levels=totals(rows),
                levels={i:totals([r for r in rows if r["level"]==i]) for i in range(8,13)})


def clocks(log):
    entries = re.findall(r"Fine step=\s*(\d+)\s+t=\s*(\S+)\s+dt=\s*(\S+)\s+a=\s*(\S+)",log)
    if len(entries)<2 or [int(e[0]) for e in entries]!=list(range(len(entries))):
        raise ValueError("Missing fine step clocks")
    return entries


def report(root, reference=None, *, primordial=False):
    def load(folder,name):
        return json.loads((folder/name).read_text())
    log = (root/"run.log").read_text()
    reader = load(root,"reader_density_check.json")
    leaves = sum(r["leaves"] for r in reader["levels"])
    result = dict(inventory=inventory(log,reference is not None,leaves,primordial),fine_steps=clocks(log),
                  initial_dm_by_rank=initial_particles(log,leaves))
    if reference is not None:
        for name in ("solver_revision.txt","selected_inputs.sha256","baseline.nml","ic_source.txt"):
            if (root/name).read_bytes()!=(reference/name).read_bytes():
                raise ValueError("Mismatched inputs: "+name)
        if reader!=load(reference,"reader_density_check.json"):
            raise ValueError("Changed density initialization")
        other = (reference/"run.log").read_text()
        initial_particles(other,leaves)
        if clocks(other)!=result["fine_steps"]:
            raise ValueError("Fine step histories differ")
        result["control_inventory"] = inventory(other,False,leaves)
        for key in ("step","aexp","gas_mass_code","mask_mass_code","dm_mass_code"):
            if not math.isclose(result["inventory"][key],result["control_inventory"][key],rel_tol=1e-10):
                raise ValueError("Different base cooling inventories: "+key)
        result["control_path"] = str(reference)
        result["thermal"] = difference(*(load(d,"density_floor_summary.json")["thermal"]
                                         for d in (reference,root)))
    return result


if __name__=="__main__":
    primordial = "--primordial" in sys.argv
    if primordial:
        sys.argv.remove("--primordial")
    print(json.dumps(report(*map(Path,sys.argv[1:]),primordial=primordial),indent=2,allow_nan=False))
