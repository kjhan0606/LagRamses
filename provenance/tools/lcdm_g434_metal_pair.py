"""Compare matched z99 thermal calls and inspect stored scalar masses."""
import json
import math
from pathlib import Path
import re


def initial_particles(log, leaves):
    ranks = re.findall(r"npart=\s*(\d+)\s*/\s*(\d+)\s+for PE=\s*(\d+)",log)
    if sorted(int(r) for _,_,r in ranks)!=list(range(1,9)):
        raise ValueError("Expected one initial particle count per Grammar rank")
    if any(int(n)>int(cap) for n,cap,_ in ranks) or sum(int(n) for n,_,_ in ranks)!=leaves:
        raise ValueError("Initial particle counts disagree with capacity or AMR leaves")
    return {int(r):int(n) for n,_,r in ranks}


def cooling_mesh(calls):
    """Reconstruct the active oct tree at the base cooling call, not at IC read."""
    # One L9 visit, two children per parent below L9. Cooling follows recursion.
    order = [12,12,11,12,12,11,10]*2+[9,8]
    if [c["level"] for c in calls]!=order:
        raise ValueError("Unexpected Group 434 cooling call sequence")
    # No further refinement between the final five postorder visits.
    # Every refined cell at L owns one oct at L+1.
    grids = 8**7
    counts = {}
    for c in reversed(calls[-5:]):
        leaves = c["leaf_updates"]
        if type(leaves) is not int or not 0<leaves<=8*grids:
            raise ValueError("Invalid active leaf count in cooling call")
        counts[c["level"]] = leaves
        grids = 8*grids-leaves
    if grids:
        raise ValueError("Final cooling calls do not cover the unit box")
    return counts


def inventory(log, metal, leaves, primordial=False, *, live_leaves=None, lowz=False, zero=False, tree=False):
    if zero and not lowz:
        raise ValueError("Zero control requires explicit composition fields")
    if live_leaves is None:
        live_leaves = leaves
    # diag_eint.f90 writes 3 header values, 18 hydro integrals and 12 counts/masses.
    pattern = r"RAR_GLOBAL_INVENTORY_V1\s*(before_cooling|after_cooling)\s+"
    parts = re.split(pattern, log)
    if parts[1::2] != ["before_cooling","after_cooling"]:
        raise ValueError("Expected one pair of base cooling inventories")
    rows = []
    for text in parts[2::2]:
        row = [float(v.replace("D","E")) for v in text.split()[:33]]
        if (len(row)!=33 or not all(map(math.isfinite,row)) or row[2]!=18
                or row[1]<=0 or row[3]<=0 or row[21]!=live_leaves):
            raise ValueError("Invalid AMR inventory")
        rows.append(row)
    before,after = rows
    if before[:7]!=after[:7] or before[8:21]!=after[8:21]:
        raise ValueError("Base cooling changed mass, momentum or passive scalars")
    # Fixed Group 434 mask, one CDM particle per initial leaf, unit box.
    # Each particle carries its original cell volume times the CDM fraction.
    if before[21:]!=after[21:]:
        raise ValueError("Base cooling changed the particle inventory")
    ancestry=None
    if tree:
        from lcdm_g434_tree import census
        ancestry=census(log,leaves)
    repeats=ancestry["active_revisits"] if tree else 0
    if before[22]!=leaves or any(before[24:29]+before[30:]) or before[29]!=repeats:
        raise ValueError("Unexpected CDM count, particle family or linked-list fault")
    expected_dm = 1. - .04930169880390167/.3149999976158142
    if not math.isclose(before[23],expected_dm,rel_tol=1e-8):
        raise ValueError("Incorrect CDM mass for Group 434")
    tracer = before[20 if metal else 8]
    if not 0 < tracer <= before[3]:
        raise ValueError("Missing or invalid zoom tracer")
    fraction = before[8]/before[3] if metal else None
    if metal and not lowz and not math.isclose(fraction,1e-50,rel_tol=1e-6):
        raise ValueError("Global metal fraction inconsistent with the reader default")
    elements = [mass/before[3] for mass in before[9:20]] if metal else None
    composition_check = None
    if lowz:
        from lcdm_g434_lowz import reader_fields
        if not metal or primordial:
            raise ValueError("Low-Z inventory requires a separate metal run")
        target = reader_fields(zero)
        # Oxygen alone carries the entire heavy-element mass. Scale the
        # tolerance to the abundance itself, never to the total gas mass.
        actual = {1:fraction,2:elements[0],3:elements[1],6:elements[4]}
        if any(actual[k]!=0 for k in target if target[k]==0):
            raise ValueError("Nonzero Z or O in explicit zero control")
        residual = {k:actual[k]/target[k]-1 for k in target if target[k]}
        heavy = math.fsum(elements[2:])
        closure = math.fsum([elements[0],elements[1],fraction])-1
        if (any(abs(x)>1.e-8 for x in residual.values()) or abs(closure)>1.e-8
                or any(x!=0 for i,x in enumerate(elements[2:],2) if i!=4)
                or not math.isclose(heavy,fraction,rel_tol=1.e-10)):
            raise ValueError("Low-Z inventory fails Z, H, He or oxygen closure")
        composition_check = dict(zero_control=zero,relative_errors_by_passive_slot=residual,
                                 h_he_z_minus_one=closure,heavy_minus_z=heavy-fraction,
                                 oxygen_mass_code=before[13],metal_mass_code=before[8])
    if primordial:
        if (not metal or not math.isclose(elements[0],.76,rel_tol=1e-6)
                or not math.isclose(elements[1],.24,rel_tol=1e-6)
                or any(abs(x)>1e-40 for x in elements[2:])):
            raise ValueError("Unexpected primordial H/He or heavy element masses")
    return dict(**({"ancestry":ancestry} if tree else {}),lowz_check=composition_check,element_fractions_slots_7_to_17=elements,primordial_checked=primordial,
                step=before[0],aexp=before[1],gas_mass_code=before[3],
                leaf_count=live_leaves,dm_count=int(before[22]),dm_mass_code=before[23],
                dm_mass_relative_error=before[23]/expected_dm-1.,
                mask_mass_code=tracer,metal_fraction=fraction,
                total_energy_before_code=before[7],total_energy_after_code=after[7],
                base_cooling_total_energy_change_code=after[7]-before[7])


def initial_gas_bounds(raw, modes, reader):
    """Bound mass without assuming the GRAFIC mask equals the active leaf set."""
    dc = modes["gas_zero_mode"]
    levels = reader["levels"]
    if (raw["candidate_group"]!=434 or raw["initial_redshift"]!=99 or modes["z"]!=99
            or modes["reference"]!="ic_deltab" or dc["cells"]!=8**8
            or not dc["consistent_with_zero"] or not abs(dc["mean_delta"])<=dc["tolerance"]
            or [row["level"] for row in levels]!=list(range(8,13))):
        raise ValueError("Unexpected Group 434 initial mass inputs")
    # The full L8 mean is known. Remove the unknown refined subset,
    # then add the finer leaves using the whole-patch extrema at each level.
    lo = hi = dc["mean_delta"]
    available = 8**8
    for row in levels:
        level = row["level"]
        n = row["leaves"]
        gas = raw["levels"][str(level)]["fields"]["ic_deltab"]
        low,high = gas["min"],gas["max"]
        if (type(n) is not int or not 0<=n<=available or not -.9<low<=high
                or not math.isfinite(high) or row["leaf_added_mass_msun"]!=0
                or row["full_min_delta"]!=low or (level==8 and not low<=lo<=high)):
            raise ValueError("Incompatible leaf counts, density extrema or floor")
        refined = available-n
        if level==8:
            lo -= high*refined/8**level
            hi -= low*refined/8**level
            fraction = refined/8**level
        else:
            lo += low*n/8**level
            hi += high*n/8**level
        available = 8*refined
    if available:
        raise ValueError("Initial leaves do not cover the unit box")
    fb = .04930169880390167/.3149999976158142
    return dict(replaced_volume_fraction=fraction,cosmic_baryon_fraction=fb,
                relative_to_cosmic_minus_one=[lo,hi],gas_mass_code=[fb*(1+lo),fb*(1+hi)])


def gas_mass_audit(bounds, state):
    """The inventory is after fine evolution, so any departure is a lower bound."""
    mass = state["gas_mass_code"]
    if not math.isfinite(mass) or mass<=0:
        raise ValueError("Invalid global gas mass")
    low,high = bounds["gas_mass_code"]
    return dict(initial=bounds,at_base_cooling_code=mass,
                within_initial_interval=low<=mass<=high,
                minimum_absolute_change_code=max(0.,mass-high,low-mass),
                total_gas_plus_cdm_code=mass+state["dm_mass_code"])


def base_energy_check(state, calls, base_leaves):
    """Only the L8 call lies inside the global before/after inventory pair."""
    base = [c for c in calls if c["level"]==8]
    if len(base)!=1 or calls[-1]["level"]!=8:
        raise ValueError("Expected one final base cooling call")
    c = base[0]
    if (c["step"]!=state["step"] or not math.isclose(c["aexp"],state["aexp"],rel_tol=1.e-13)
            or c["leaf_updates"]!=base_leaves or c["nonfinite_cells"]):
        raise ValueError("Unmatched base cooling call")
    delta = state["base_cooling_total_energy_change_code"]
    accepted = c["committed_energy_code"]
    unit = c["energy_unit_erg"]
    before,after = state["total_energy_before_code"],state["total_energy_after_code"]
    if not all(math.isfinite(x) and x>0 for x in (before,after,unit)):
        raise ValueError("Invalid global energy or conversion")
    # Conservative roundoff scale for two sums of nonnegative cell energies.
    # The signed cell increments have absolute sum at most before + after.
    # Allow all leaves on one rank and the eight-rank reduction for each sum.
    neps = (state["leaf_count"]+16)*2.**-53
    allowance = 2.*neps/(1.-neps)*(before+after)
    residual = delta-accepted
    if not math.isfinite(residual) or abs(residual)>allowance:
        raise ValueError(f"Base cooling energy mismatch {residual} exceeds {allowance}")
    return dict(global_change_erg=delta*unit,accepted_erg=accepted*unit,
                residual_erg=residual*unit,roundoff_allowance_erg=allowance*unit,
                accepted_exceeds_allowance=abs(accepted)>allowance)


def difference(control, metal, sign="metal enabled minus control"):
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
    return dict(sign=sign,calls=rows,all_levels=totals(rows),
                levels={i:totals([r for r in rows if r["level"]==i]) for i in range(8,13)})


def clocks(log):
    entries = re.findall(r"Fine step=\s*(\d+)\s+t=\s*(\S+)\s+dt=\s*(\S+)\s+a=\s*(\S+)",log)
    if len(entries)<2 or [int(e[0]) for e in entries]!=list(range(len(entries))):
        raise ValueError("Missing fine step clocks")
    return entries


def matched_clock(root, reference):
    """Separate changes in composition from changes in the time integral."""
    modes = [(d/"clock_mode.txt").exists() for d in (root,reference)]
    if not any(modes):
        return "legacy"
    if not all(modes):
        raise ValueError("Missing cooling clock provenance")
    clocks = []
    for folder in (root,reference):
        mode = (folder/"clock_mode.txt").read_text().strip()
        clock = json.loads((folder/"thermal_pair.json").read_text())["clock_audit"]["native_clock"]
        if mode != "integrated" or clock["mode"] != mode or clock["checked_calls"] != 16:
            raise ValueError("Expected sixteen integrated cooling calls")
        ratios = clock["duration_ratios"]
        if len(ratios)!=16 or not all(0 < x < 1 for x in ratios) or not 0 < clock["integrated_Myr"] < math.inf:
            raise ValueError("Invalid cooling duration")
        clocks.append(clock)
    if clocks[0] != clocks[1]:
        raise ValueError("Cooling durations changed with composition")
    return "integrated"


def report(root, reference=None, *, primordial=False, lowz=False, zero=False):
    def load(folder,name):
        return json.loads((folder/name).read_text())
    log = (root/"run.log").read_text()
    reader = load(root,"reader_density_check.json")
    leaves = sum(r["leaves"] for r in reader["levels"])
    levels = reader["levels"]
    if [row["level"] for row in levels]!=list(range(8,13)):
        raise ValueError("Expected Group 434 levels 8 to 12")
    calls = load(root,"density_floor_summary.json")["thermal"]["budget"]["calls"]
    live = cooling_mesh(calls)
    result = dict(inventory=inventory(log,reference is not None,leaves,primordial,
                                      live_leaves=sum(live.values()),lowz=lowz,zero=zero),
                  fine_steps=clocks(log),initial_dm_by_rank=initial_particles(log,leaves),
                  cooling_leaves_by_level=live,initial_leaves=leaves)
    result["base_energy"] = base_energy_check(result["inventory"],calls,live[8])
    bounds = initial_gas_bounds(load(root,"geometry_z99.json"),load(root,"density_velocity.json"),reader)
    result["gas_mass_audit"] = gas_mass_audit(bounds,result["inventory"])
    if reference is not None:
        result["composition_clock"] = matched_clock(root,reference)
        for name in ("solver_revision.txt","selected_inputs.sha256","baseline.nml","ic_source.txt"):
            if (root/name).read_bytes()!=(reference/name).read_bytes():
                raise ValueError("Mismatched inputs: "+name)
        if reader!=load(reference,"reader_density_check.json"):
            raise ValueError("Changed density initialization")
        other = (reference/"run.log").read_text()
        initial_particles(other,leaves)
        if clocks(other)!=result["fine_steps"]:
            raise ValueError("Fine step histories differ")
        control_calls = load(reference,"density_floor_summary.json")["thermal"]["budget"]["calls"]
        if cooling_mesh(control_calls)!=live:
            raise ValueError("Different active meshes at base cooling call")
        result["control_inventory"] = inventory(other,False,leaves,live_leaves=sum(live.values()))
        result["control_base_energy"] = base_energy_check(result["control_inventory"],control_calls,live[8])
        for key in ("step","aexp","gas_mass_code","mask_mass_code","dm_mass_code"):
            if not math.isclose(result["inventory"][key],result["control_inventory"][key],rel_tol=1e-10):
                raise ValueError("Different base cooling inventories: "+key)
        result["control_path"] = str(reference)
        result["thermal"] = difference(*(load(d,"density_floor_summary.json")["thermal"]
                                         for d in (reference,root)))
        if lowz:
            result["thermal"]["sign"] = ("zero-Z" if zero else "oxygen-only low-Z")+" minus metal-disabled thermal control"
    return result


def composition(control, metal, primordial):
    """Separate the metal switch from explicit H and He at fixed metal floor."""
    for folder in (control,metal,primordial):
        if "RAMSES_dumps=0" not in (folder/"COMPLETE").read_text().splitlines():
            raise ValueError("Expected completed reader without dumps")
    if (metal/"effective.nml").read_bytes()!=(primordial/"effective.nml").read_bytes():
        raise ValueError("Different metal-enabled settings")
    original = (control/"effective.nml").read_text()
    flag = "  metal=.false.\n"
    if original.count(flag)!=1 or original.replace(flag,"  metal=.true.\n")!=(metal/"effective.nml").read_text():
        raise ValueError("Different thermal control settings")
    if len({(d/"solver_build_payload.sha256").read_bytes() for d in (control,metal,primordial)})!=1:
        raise ValueError("Different solver payloads")
    switch = report(metal,control)
    combined = report(primordial,control,primordial=True)
    if any(abs(x)>1e-40 for x in switch["inventory"]["element_fractions_slots_7_to_17"]):
        raise ValueError("Metal control already contains elements")
    if switch["initial_dm_by_rank"]!=combined["initial_dm_by_rank"]:
        raise ValueError("Changed initial particle distribution")
    # Subtract the original per-call energies directly. Differencing two
    # large offsets from the thermal control can lose a small H/He signal.
    def thermal(folder):
        return json.loads((folder/"density_floor_summary.json").read_text())["thermal"]
    explicit = difference(thermal(metal),thermal(primordial),
                          sign="explicit H and He minus metal enabled without element ICs")
    combined["thermal"]["sign"] = "explicit H and He with metals minus thermal control"
    return dict(paths=[str(d.resolve()) for d in (control,metal,primordial)],
                base_energy=dict(control=switch["control_base_energy"],metal=switch["base_energy"],
                                 primordial=combined["base_energy"]),
                control_inventory=switch["control_inventory"],metal_inventory=switch["inventory"],
                primordial_inventory=combined["inventory"],metal_switch=switch["thermal"],
                explicit_h_he=explicit,combined=combined["thermal"])


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("control",type=Path,nargs="?")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--primordial",action="store_true")
    modes.add_argument("--lowz",action="store_true")
    parser.add_argument("--zero",action="store_true")
    parser.add_argument("--metal-control",type=Path)
    args = parser.parse_args()
    if args.zero and not args.lowz:
        parser.error("--zero requires --lowz")
    if args.primordial and args.control is None:
        parser.error("Primordial mode requires a thermal control")
    if args.metal_control is not None:
        if not args.primordial:
            parser.error("Three-way comparison requires --primordial")
        result = composition(args.control,args.metal_control,args.root)
    else:
        result = report(args.root,args.control,primordial=args.primordial,lowz=args.lowz,zero=args.zero)
    print(json.dumps(result,indent=2,allow_nan=False))
