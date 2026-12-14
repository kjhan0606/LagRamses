"""Register and score synthetic recoveries of a frozen six-ring prediction."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from rar_one_pair import compare, fingerprint, freeze

TRUTHS = ("qumond","halo","smooth_null")
OUTCOMES = ("qumond","halo","abstain","failed")


def register(data,lock,family,trials):
    """Freeze predictions plus a complete manifest before mock kinematic recovery."""
    if freeze(data)!=lock:
        raise ValueError("Selection changed")
    prediction = None
    if lock["choice"] is not None:
        prediction = compare(data,lock,family)
    elif family is not None:
        raise ValueError("No pair permits no family comparison")
    if not isinstance(trials,list) or not trials:
        raise ValueError("Missing mock roster")
    ids,noise,groups = set(),set(),{}
    for row in trials:
        if set(row)!={"id","noise_id","scenario","truth"} or not all(
                isinstance(v,str) and v.strip()==v and v for v in row.values()):
            raise ValueError("Invalid trial identifiers")
        if row["id"] in ids or row["noise_id"] in noise:
            raise ValueError("Repeated trial or noise identity")
        ids.add(row["id"])
        noise.add(row["noise_id"])
        groups.setdefault(row["scenario"],set()).add(row["truth"])
    if any(s!=set(TRUTHS) for s in groups.values()):
        raise ValueError("Each scenario needs both truths and a smooth null")
    return dict(rule="one_pair_all_cases_v1",selection=lock,prediction=prediction,trials=trials)


def classify(data,plan,recovered):
    """Decide without access to the injected class or mock scenario."""
    if set(recovered)=={"failure"}:
        if not isinstance(recovered["failure"],str) or not recovered["failure"].strip():
            raise ValueError("Missing failure reason")
        return dict(outcome="failed",reason=recovered["failure"])
    if set(recovered)!={"total_m_s2"} or set(recovered["total_m_s2"])!=set(data["cases"]):
        raise ValueError("Missing recovery case or unexpected fields")
    choice = plan["selection"]["choice"]
    pred = plan["prediction"]
    values = {}
    for case,profile in recovered["total_m_s2"].items():
        a = np.asarray(profile,float)
        if a.shape!=(len(data["radii_kpc"]),) or not np.isfinite(a).all():
            raise ValueError("Malformed mock profile")
        if choice is not None:
            idx = choice["indices"]
            if np.any(a[idx]<=0):
                return dict(outcome="failed",reason="nonpositive_selected_acceleration")
            g = np.asarray(data["cases"][case]["baryon_m_s2"])[idx]
            simple = g*(.5+np.sqrt(.25+data["a0_m_s2"]/g))
            values[case] = float(np.asarray(choice["weights"])@np.log10(a[idx]/simple))
    if choice is None:
        return dict(outcome="abstain",reason="no_signed_pair")
    if not pred["passes_supplied_family"]:
        return dict(outcome="abstain",reason="no_registered_clearance")
    width = pred["half_width_dex"]
    q = all(abs(v-choice["qumond_residual_dex"][k])<=width for k,v in values.items())
    # The same named halo must work in all reductions.
    matched = [name for name,model in pred["halo_residual_dex"].items()
               if all(abs(v-model[k])<=width for k,v in values.items())]
    if q and matched:
        raise ValueError("Separated predictions give conflicting labels")
    result = dict(residual_dex=values,matched_haloes=sorted(matched))
    if q or matched:
        return dict(outcome="qumond" if q else "halo",reason="compatible",**result)
    return dict(outcome="abstain",reason="no_common_profile",**result)


def summary(rows):
    counts = Counter(x["outcome"] for x in rows)
    n = len(rows)
    decisions = counts["qumond"]+counts["halo"]
    return dict(planned=n,counts={k:counts[k] for k in OUTCOMES},
                decision_fraction=decisions/n,successful_recovery_fraction=1-counts["failed"]/n,
                rates={k:counts[k]/n for k in OUTCOMES})


def evaluate(data,lock,family,plan,recoveries):
    if register(data,lock,family,plan["trials"])!=plan or recoveries["plan_sha256"]!=fingerprint(plan):
        raise ValueError("Changed registration")
    records = recoveries["records"]
    if set(records)!={row["id"] for row in plan["trials"]}:
        raise ValueError("Account for every trial explicitly")
    outcomes = {key:classify(data,plan,records[key]) for key in records}
    groups = {}
    for row in plan["trials"]:
        groups.setdefault(row["scenario"],{}).setdefault(row["truth"],[]).append(outcomes[row["id"]])
    return dict(plan_sha256=fingerprint(plan),recoveries_sha256=fingerprint(recoveries),
                scenarios={s:{k:summary(rows) for k,rows in group.items()} for s,group in groups.items()},
                outcomes=outcomes,scope="Synthetic recovery conditional on the registered inputs and supplied family.")


def unique(pairs):
    if len(dict(pairs))!=len(pairs):
        raise ValueError("Duplicate JSON key")
    return dict(pairs)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("data","lock","family","roster_or_plan","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--recoveries",type=Path)
    args = parser.parse_args()
    def read(path):
        return json.loads(path.read_text(),object_pairs_hook=unique)
    inputs = tuple(map(read,(args.data,args.lock,args.family,args.roster_or_plan)))
    result = evaluate(*inputs,read(args.recoveries)) if args.recoveries else register(*inputs)
    text = json.dumps(result,allow_nan=False,indent=2)
    with args.output.open("x") as f:
        f.write(text+"\n")
