"""Compare three paired step sizes at fixed gas IC and fixed endpoint."""
import json
from pathlib import Path
import sys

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


def contrast(a,b):
    return {key:a[key]-b[key] for key in a}


def verify(parent, root):
    reference = None
    cases = {}
    fields, budgets = [], []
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
    return dict(parent=1747147,dt=[.02,.01,.005],metrics=metrics,energy_gap_changes=shifts,
                energy_gaps=[split(w,g["internal_energy"],b) for g,b in zip(gaps,budgets)],cases=cases)


if __name__=="__main__":
    print(json.dumps(verify(Path(sys.argv[1]),Path.cwd()),indent=2,allow_nan=False))
