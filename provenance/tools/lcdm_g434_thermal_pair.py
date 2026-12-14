"""Match the z99 thermal initialization to the completed adiabatic reader."""
import argparse
import json
import math
from pathlib import Path


def settings(reference, current, metal=False):
    if metal:
        if reference.count("  metal=.false.\n")!=1:
            raise ValueError("Unexpected reference metal settings")
        reference = reference.replace("  metal=.false.\n","  metal=.true.\n")
    anchor = "  cooling=.false.\n  haardt_madau=.false.\n"
    thermal = ("  cooling=.true.\n  haardt_madau=.true.\n  cooling_method='original'\n"
               "  cooling_varmax=4.0d0\n  J21=0.0d0\n  z_reion=8.5d0\n")
    if reference.count(anchor)!=1 or reference.replace(anchor,thermal)!=current:
        raise ValueError("Run settings differ outside the thermal operator")


def paired(reference, current, summary):
    if reference["levels"] != current["levels"] or summary["status"]!="detailed":
        raise ValueError("Changed initial gas densities, leaf counts or corrections")
    budget = summary["thermal"]["budget"]
    if budget["nonfinite_updates"]:
        raise ValueError("Nonfinite source update")
    rows = []
    for level in range(8,13):
        calls = [r for r in budget["calls"] if r["level"]==level]
        updates = sum(r["leaf_updates"] for r in calls)
        if updates<=0:
            raise ValueError(f"Missing thermal updates on level {level}")
        def energy(name):
            return math.fsum(r[name+"_code"]*r["energy_unit_erg"] for r in calls)
        pos,neg,stored = map(energy,("heating_rhs","cooling_rhs","committed_energy"))
        rows.append(dict(level=level,calls=len(calls),leaf_updates=updates,
                         net_source_erg=pos-neg,stored_change_erg=stored,
                         stored_minus_source_erg=stored-(pos-neg)))
    return dict(baseline_job=1746923,matched_initial_density=True,levels=rows,
                initial_T_over_mu_K=summary["thermal"]["initial_T_over_mu_K"],
                scope="Net thermal increments, including repeated updates, before reionization.")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root",type=Path)
    parser.add_argument("--settings",action="store_true")
    parser.add_argument("--metal",action="store_true")
    args = parser.parse_args()
    settings((args.root/"baseline.nml").read_text(),(args.root/"effective.nml").read_text(),
             metal=args.metal)
    if not args.settings:
        data = [json.loads((args.root/name).read_text()) for name in
                ("baseline_density.json","reader_density_check.json","density_floor_summary.json")]
        print(json.dumps(dict(paired(*data),metal_enabled=args.metal),indent=2,allow_nan=False))
