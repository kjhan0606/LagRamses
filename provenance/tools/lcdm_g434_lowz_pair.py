"""Difference the original integrated cooling calls at fixed H and metal switch."""
import argparse
import json
from pathlib import Path

from lcdm_g434_clock_pair import COMMON, verified
from lcdm_g434_lowz import reader_fields
from lcdm_g434_metal_pair import cooling_mesh, difference, matched_clock
from lcdm_g434_thermal_pair import settings


REVISIONS = dict(reader="d6a7f13f5b843422a20b01a9d836114fb86b0752",
                 cooling="423a03bfffe88b02e3a299721de3482cde1a0a22")


def cooling_convention(root):
    """Nominal source constants, independent of the passive composition ledger."""
    entries = [line.split("=",1) for line in (root/"build_revisions.txt").read_text().splitlines()]
    revisions = dict(entries)
    if len(entries)!=len(revisions) or any(revisions.get(k)!=v for k,v in REVISIONS.items()):
        raise ValueError("Unverified cooling composition convention")
    h = reader_fields(True)[2]
    if reader_fields(False)[2]!=h:
        raise ValueError("Unmatched passive hydrogen")
    x = .76
    return dict(source_defaults=dict(X=x,Y=.24),passive_initial_H=h,
                nominal_nH_over_passive_nH=x/h,
                nominal_time_max_over_passive_time_max=(x/h)**2,
                scope="Fixed gas density above floor and fixed proper step. "
                      "time_max is the solver integration variable, not a cooling rate or physical time.")


def load(root, zero):
    if ((root/"FAILED").exists() or "RAMSES_dumps=0" not in (root/"COMPLETE").read_text().splitlines()
            or any(root.glob("output_[0-9]*")) or any(root.glob("backup_[0-9]*"))):
        raise ValueError("Expected completed reader without snapshots")
    verified(root,"artifacts.sha256",("inputs.sha256","scalar_inventory.json",
                                     "density_floor_summary.json","thermal_pair.json","reader_density_check.json"))
    hashes = verified(root,"inputs.sha256",COMMON+("control.sha256","clock_mode.txt","lcdm_g434_lowz.py"))
    verified(root,"inputs.sha256",("scalar_layout.json","lowz.sha256"))
    verified(root,"lowz.sha256",tuple(f"ic{i}/ic_pvar_{slot:05d}" for i in range(8,13)
                                     for slot in reader_fields(zero)))
    settings((root/"baseline.nml").read_text(),(root/"effective.nml").read_text(),metal=True)
    def read(name):
        return json.loads((root/name).read_text())
    layout = read("scalar_layout.json")
    state = read("scalar_inventory.json")
    check = state["inventory"]["lowz_check"]
    if (layout["zero_control"] is not zero or check["zero_control"] is not zero
            or layout["passive_fractions"]!={str(i):v for i,v in reader_fields(zero).items()}
            or not state["gas_mass_audit"]["within_initial_interval"]):
        raise ValueError("Invalid composition or gas mass")
    thermal = read("density_floor_summary.json")["thermal"]
    cooling_mesh(thermal["budget"]["calls"])
    return hashes,read("reader_density_check.json"),state,thermal


def compare(zero, low):
    a,da,sa,ta = load(zero,True)
    b,db,sb,tb = load(low,False)
    if a!=b or da!=db or any(sa[k]!=sb[k] for k in
                            ("control_path","fine_steps","initial_dm_by_rank","cooling_leaves_by_level")):
        raise ValueError("Unmatched initial conditions, executable, clocks or control")
    if matched_clock(zero,low)!="integrated":
        raise ValueError("Integrated clocks required")
    return dict(zero=str(zero),low=str(low),common_sha256=a,
                equilibrium_composition=cooling_convention(zero),
                zero_inventory=sa["inventory"],low_inventory=sb["inventory"],
                zero_vs_metal_disabled=sa["thermal"],
                low_vs_zero=difference(ta,tb,sign="low Z minus zero Z at H=0.75 with metals enabled"),
                low_vs_metal_disabled=sb["thermal"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("zero",type=Path)
    parser.add_argument("low",type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.zero,args.low),indent=2,allow_nan=False))
