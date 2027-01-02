"""Rehearse the expanded QUMOND restart from the actual G451 writer at z=29."""
import hashlib
import json
import math
from pathlib import Path
import sys

from g451_rank_epoch import apply_workspace, replace, verify_output, workspace
from g451_z39_fft_replay import comparison

PARENT = Path("/gpfs/kjhan/RAR_QUMOND/runs/g451_z29_q_1913546")
DECK = "c01efe7ef06a70885c850a7694789477c88103848b8736b880829215c3c1f7e0"
SWITCHES = ("RAR_QUMOND_REGRID_GUESS", "RAR_QUMOND_REGRID_SECANT", "RAR_QUMOND_REGRID_GAS_HISTORY")
NSTEP = 3


def deck(text, stop):
    """Change only restart number, output clocks and the two planned capacities."""
    if hashlib.sha256(text.encode()).hexdigest() != DECK:
        raise ValueError("unexpected production namelist")
    if stop != "@STOP@" and (type(stop) is not int or not 779 < stop-NSTEP <= 1291):
        raise ValueError("invalid restart step")
    text = replace(text, "nrestart", 5, 6)
    text = replace(text, "nstepmax", 1291, stop)
    text = replace(text, "aout", format(1/30, ".17g"), "1.1")
    return apply_workspace(text, "q", dict(route="same29", **workspace("q", "same29")))


def check_parent(s):
    if (s["model"] != "q" or not math.isclose(s["aexp"], 1/30, rel_tol=1e-11, abs_tol=0.)
            or type(s["step"]) is not int or not 779 < s["step"] <= 1291
            or type(s["leaves"]) is not int or s["leaves"] < 256**3):
        raise ValueError("wrong writer or epoch")
    counts = [s[k] for k in ("particles", "active_stars", "sinks", "cumulative_births")]
    if any(type(n) is not int or n < 0 for n in counts):
        raise ValueError("unverified particle inventory")
    return not any(counts)


def prepare():
    summary = json.loads((PARENT/"summary.json").read_text())
    if verify_output(PARENT, "q") != PARENT/"output_00006/data_00006.h5":
        raise ValueError("wrong output")
    eligible = check_parent(summary)
    stop = summary["step"] + NSTEP
    config = deck((PARENT/"effective.nml").read_text(), stop)
    if config != Path("template.nml").read_text().replace("@STOP@", str(stop)):
        raise ValueError("unexpected restart settings")
    Path("effective.nml").write_text(config)
    return dict(writer=1913546, eligible=eligible, start=summary["step"], stop=stop, leaves=summary["leaves"],
                source_aexp=summary["aexp"], nsinkmax=2000, nparttot=67108864, nrestart=6,
                noutput=1, aout=1.1, tout=1.e100, foutput=10**9, fbackup=10**9, dumps=0, backups=0)


def compare_runtime(controls, candidates):
    if len(controls) != 2 or len(candidates) != 2 or not controls[0]:
        raise ValueError("missing paired runs")
    for settings in controls:
        if settings != controls[0] or any(key in settings for key in SWITCHES):
            raise ValueError("uncontrolled predictor")
    expected = dict(controls[0], **dict.fromkeys(SWITCHES, "1"))
    if any(settings != expected for settings in candidates):
        raise ValueError("other runtime switches differ")


def measure():
    state = json.loads(Path("epoch.json").read_text())
    if not state["eligible"] or state["stop"] != state["start"]+NSTEP:
        raise ValueError("invalid replay interval")
    def settings(arm):
        return dict(row.split("=", 1) for row in (Path(arm)/"runtime.txt").read_text().splitlines())
    compare_runtime([settings(f"reference_{x}") for x in ("first", "second")],
                    [settings(f"remap_{x}") for x in ("first", "second")])
    result = comparison(Path("."), "remap", start=state["start"], leaves=state["leaves"], redshift=29)
    if not state["source_aexp"] < result["final_scale_factor"] < .04:
        raise ValueError("trial outside the next interval")
    result["reference_writer"] = state["writer"]
    result["step_time_reduction"] = [1-1/r for r in result["warm_step_speedup_per_order"]]
    result["both_orders_faster"] = min(result["step_time_reduction"]) > 0
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require Python assertions")
    if sys.argv[1] == "stage":
        Path("template.nml").write_text(deck((PARENT/"effective.nml").read_text(), "@STOP@"))
    else:
        print(json.dumps({"prepare": prepare, "measure": measure}[sys.argv[1]](), indent=2, allow_nan=False))
