"""One adaptive Group 434 thermal startup with the original phase and CIC diagnostics."""
import json
from pathlib import Path
import sys

from lcdm_g434_adaptive_start import ARCHIVE, check_stage, decks, prepare
from lcdm_g434_cic_audit import summarize as cic_summary
from lcdm_g434_density_floor_summary import summarize, thermal_budget, unique_logged_value
from lcdm_g434_headers import check
from lcdm_g434_metal_pair import (base_energy_check, cooling_mesh, gas_mass_audit,
                                  initial_gas_bounds, inventory)
from lcdm_g434_startup_audit import audit
from lcdm_g434_thermal_pair import audit_clocks, check_integrals, settings


def thermal_deck(reference):
    if reference!=decks()["adaptive"]:
        raise ValueError("Unexpected reference deck")
    result = reference.replace("  cooling=.false.\n  haardt_madau=.false.\n",
        "  cooling=.true.\n  haardt_madau=.true.\n  cooling_method='original'\n"
        "  cooling_varmax=4.0d0\n  J21=0.0d0\n  z_reion=8.5d0\n")
    settings(reference,result)
    return result


def stage(root,source,ref):
    prepare(root,source,adaptive_only=True)
    folder = root/"adaptive"
    check_stage(folder,"adaptive",source)
    reference = (ref/"effective.nml").read_text()
    path = folder/"effective.nml"
    if path.read_text()!=reference:
        raise ValueError("Adaptive control mismatch")
    path.write_text(thermal_deck(reference))
    settings(reference,path.read_text())
    (folder/"geometry_z99.json").write_bytes((ARCHIVE.parent/"measured/geometry_z99.json").read_bytes())
    report = check(folder,metal=True,primordial=True,startup_l13=True)
    write(folder/"header.json",report)


def validate(folder,ref,tree=False):
    settings((ref/"effective.nml").read_text(),(folder/"effective.nml").read_text())
    prior = json.loads((ref/"audit.json").read_text())
    current = audit(folder,cooling_reference=prior)
    log = (folder/"run.log").read_text()
    if "Computing cooling model" not in log or current["step"]["l13_grids"]:
        raise ValueError("Expected native cooling and L8 to L12 only")
    budget = thermal_budget(log)
    if not budget or budget["nonfinite_updates"]:
        raise ValueError("Missing or nonfinite thermal history")
    summary = summarize(log,expected_redshift=99)
    summary["thermal"] = dict(budget=budget,coarse_table_updates=log.count("Computing new cooling table"),
        initial_T_over_mu_K=unique_logged_value(r"^\s*Starting with T/mu \(K\)\s*=\s*(\S+)",log))
    calls = budget["calls"]
    live = cooling_mesh(calls)
    state = inventory(log,True,current["initial"]["total_particles"],primordial=True,
                      live_leaves=sum(live.values()),tree=tree)
    bounds = initial_gas_bounds(json.loads((folder/"geometry_z99.json").read_text()),
        json.loads((ARCHIVE/"density_velocity.json").read_text()),current["density"])
    mass = gas_mass_audit(bounds,state)
    if not mass["within_initial_interval"]:
        raise ValueError("Gas mass outside conservative initial bounds")
    current.update(thermal=summary["thermal"],inventory=state,gas_mass_check=mass,
        live_leaves_at_base_cooling=live,base_energy=base_energy_check(state,calls,live[8]),
        clocks=audit_clocks(log,summary),proper_time=check_integrals(log,calls,"integrated"),
        adiabatic_step=prior["step"])
    if tree:
        from lcdm_g434_tree import replay
        current["replay"]=replay(log,ref.parents[1]/"g434_cool13_1751862/adaptive/run.log.gz")
    write(folder/"cic.json",cic_summary(log))
    write(folder/"audit.json",current)


def write(path,value):
    with path.open("x") as stream:
        json.dump(value,stream,indent=2,allow_nan=False)


if __name__=="__main__":
    action,source,ref = sys.argv[1:]
    if action=="prepare":
        stage(Path.cwd(),Path(source),Path(ref))
    elif action in ("audit","tree"):
        validate(Path.cwd(),Path(ref),tree=action=="tree")
    else:
        raise ValueError(action)
