"""Compare three paired step sizes at fixed gas IC and fixed endpoint."""
import json
import math
from pathlib import Path

import numpy as np

from check_qumond_cosmo_step import check_case, paired_gap


def inner(w, x, y):
    return float(w @ (x*y).reshape(len(w),-1).sum(axis=1))


def trend(w, coarse, middle, fine):
    first, second = middle-coarse, fine-middle
    left, right = (np.sqrt(inner(w,x,x)) for x in (first,second))
    return dict(change_norms=[left,right],
                apparent_order=float(np.log2(left/right)) if left and right else None,
                change_cosine=inner(w,first,second)/(left*right) if left and right else None)


def split(w, target, terms):
    """Signed projections preserve cancellation. Components are bookkeeping terms."""
    total = sum(terms.values())
    norm2 = inner(w,target,target)
    residue = total-target
    error = np.sqrt(inner(w,residue,residue))
    return dict(closure_norm=error,relative_closure=error/np.sqrt(norm2) if norm2 else None,
                contributions={k:dict(norm=np.sqrt(inner(w,v,v)),
                                      signed_share=inner(w,target,v)/norm2 if norm2 else None)
                               for k,v in terms.items()})


def cooling_bound(cases, left, right, change_norm, *, whole_call=False):
    """Bound the L2 norm of the signed source change on the fixed z49 mesh."""
    volumes = {3:448/8**3,4:504/8**4,5:64/8**5}
    steps = {"":2,"_half":4,"_quarter":8}
    terms = {level:[] for level in volumes}
    if not math.isfinite(change_norm) or change_norm<0 or steps[right]!=2*steps[left]:
        raise ValueError("Invalid timestep pair")
    for suffix,sign in ((right,1),(left,-1)):
        for model,sector in (("qumond",1),("newtonian",-1)):
            calls = cases[model+suffix]["thermal"]["calls"]
            expected = {(i,l) for i in range(steps[suffix]) for l in volumes}
            for call in calls:
                key = call["step"],call["level"]
                level = key[1]
                amount = call["whole_call_energy_code" if whole_call else "accepted_energy_code"]
                if (key not in expected or not math.isfinite(amount)
                        or call["owned_volume"]!=volumes[level]
                        or call["leaf_records"]!=volumes[level]*8**level):
                    raise ValueError("Inconsistent fixed-mesh cooling receipt")
                expected.remove(key)
                terms[level].append(sign*sector*amount)
            if expected:
                raise ValueError("Missing cooling receipt")
    integrated = {l:math.fsum(t) for l,t in terms.items()}
    # Orthogonal projection onto functions constant within each AMR level.
    lower = math.hypot(*(x/math.sqrt(volumes[l]) for l,x in integrated.items()))
    return dict(integrated_by_level=integrated,source_norm_lower=lower,
                source_over_change_lower=lower/change_norm if change_norm else None,
                remainder_norm_lower=max(0.,lower-change_norm),
                source_remainder_cosine_upper=-math.sqrt(1-(change_norm/lower)**2)
                    if lower>change_norm else None)


def contrast(a,b):
    return {key:a[key]-b[key] for key in a}


def external_contrasts(w, fields, zero):
    """Separate the force-law contrast at zero field from the imposed field response."""
    if len(fields) != 3 or len(zero) != 3:
        raise ValueError("Expected all three matched timesteps")
    out = {}
    for key in zero[0]:
        ext, newton = ([pair[i][key] for pair in fields] for i in (0,1))
        bare = [case[key] for case in zero]
        total = [x-y for x,y in zip(ext,newton)]
        gravity = [x-y for x,y in zip(bare,newton)]
        response = [x-y for x,y in zip(ext,bare)]
        def compare(a,b,d):
            return dict(trend=trend(w,*d),comparisons=[
                paired_gap(w,a[i],b[i],a[i+1],b[i+1]) for i in (0,1)])
        out[key] = dict(zero_minus_newton=compare(bare,newton,gravity),
                        imposed_minus_zero=compare(ext,bare,response),
                        decomposition=[split(w,t,dict(zero_minus_newton=g,imposed_minus_zero=e))
                                       for t,g,e in zip(total,gravity,response)])
    return out


def verify(parent, root, zero_field=False):
    reference = None
    cases = {}
    fields, budgets, zero = [], [], []
    for folder,suffix,steps in ((parent,"",2),(parent,"_half",4),(root,"_quarter",8)):
        pair, ledger = [], []
        for model in ("qumond","newtonian"):
            name = model+suffix
            entries = {}
            stats, states, endpoint = check_case(folder/name,steps,.04/steps,True,True,entries)
            if reference is None:
                reference = states[0][:,:8]
                w = reference[:,5]**3
                end = stats["time"][-1], stats["a"][-1], stats["stellar_clock"]["integrated_gyr"]
            np.testing.assert_array_equal(states[0][:,:8],reference)
            np.testing.assert_allclose([stats["time"][-1],stats["a"][-1]],end[:2],rtol=1.e-12,atol=0.)
            np.testing.assert_allclose(stats["stellar_clock"]["integrated_gyr"],end[2],rtol=1.e-8,atol=0.)
            np.testing.assert_allclose(sum(entries.values()),endpoint["internal_energy"],rtol=1.e-12,atol=0.)
            cases[name] = stats
            pair.append(endpoint)
            ledger.append(entries)
        if zero_field:
            name = "qumond_zero"+suffix
            stats, states, endpoint = check_case(root/name,steps,.04/steps,True,True,external_y=0.)
            np.testing.assert_array_equal(states[0][:,:8],reference)
            for key in ("time","a"):
                np.testing.assert_allclose(stats[key],cases["qumond"+suffix][key],rtol=1.e-12,atol=0.)
            np.testing.assert_allclose(stats["stellar_clock"]["integrated_gyr"],end[2],rtol=1.e-8,atol=0.)
            cases[name] = stats
            zero.append(endpoint)
        fields.append(pair)
        budgets.append(contrast(*ledger))
    gaps = [contrast(*pair) for pair in fields]
    metrics = {}
    for key in gaps[0]:
        q,n = ([pair[i][key] for pair in fields] for i in (0,1))
        metrics[key] = dict(qumond=trend(w,*q),newtonian=trend(w,*n),
                            difference=trend(w,*(g[key] for g in gaps)),
                            comparisons=[paired_gap(w,q[i],n[i],q[i+1],n[i+1]) for i in range(2)])
    archive = json.loads((parent/"summary.json").read_text())["paired_step_gap_l2_code_units"]
    for key,values in archive.items():
        for item,value in values.items():
            np.testing.assert_allclose(metrics[key]["comparisons"][0][item],value,rtol=1.e-10,atol=0.)
    shifts = [split(w,gaps[i+1]["internal_energy"]-gaps[i]["internal_energy"],
                    contrast(budgets[i+1],budgets[i])) for i in range(2)]
    for i,(left,right) in enumerate((("","_half"),("_half","_quarter"))):
        change = metrics["internal_energy"]["comparisons"][i]["gap_change"]
        bound = cooling_bound(cases,left,right,change)
        bound["whole_call_check"] = cooling_bound(cases,left,right,change,whole_call=True)
        source = budgets[i+1]["cooling"]-budgets[i]["cooling"]
        remainder = gaps[i+1]["internal_energy"]-gaps[i]["internal_energy"]-source
        for level,value in bound["integrated_by_level"].items():
            use = reference[:,1]==level
            np.testing.assert_allclose(w[use]@source[use],value,atol=1e-21,rtol=1e-10)
        c,r = (np.sqrt(inner(w,t,t)) for t in (source,remainder))
        bound.update(source_norm=c,remainder_norm=r,
                     source_remainder_cosine=inner(w,source,remainder)/(c*r) if c and r else None)
        shifts[i]["source_cancellation"] = bound
    report = dict(parent=1747147,dt=[.02,.01,.005],metrics=metrics,energy_gap_changes=shifts,
                energy_gaps=[split(w,g["internal_energy"],b) for g,b in zip(gaps,budgets)],cases=cases)
    if zero_field:
        report["external_field"] = external_contrasts(w,fields,zero)
    return report


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("parent",type=Path)
    parser.add_argument("--zero-field",action="store_true")
    args = parser.parse_args()
    print(json.dumps(verify(args.parent,Path.cwd(),args.zero_field),indent=2,allow_nan=False))
