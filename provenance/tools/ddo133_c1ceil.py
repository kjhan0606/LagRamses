"""Empirical ceilings for two threshold decisions on a fixed signed margin."""
import numpy as np


def ceiling(margins,label,domain,max_wrong=28):
    # Each vector holds one age and true source. Positive scores favour Q.
    q = [np.sort(v) for (age,name),v in margins.items() if name=='q']
    h = [np.sort(v) for (age,name),v in margins.items() if name!='q']
    assert q and h and all(len(v)==576 and np.isfinite(v).all() for v in q+h)
    upper = max(v[-max_wrong-1] for v in h)
    lower = min(v[max_wrong] for v in q)
    # Strict tail inequalities include no boundary ties.
    assert max(sum(v>upper) for v in h)<=max_wrong
    assert max(sum(v<lower) for v in q)<=max_wrong
    qcap = min(sum(v>upper) for v in q)
    hcap = min(sum(v<lower) for v in h)
    if lower<=upper:
        worst = min(qcap,hcap)
    else:
        # A shared cut in the overlap meets both error budgets.
        mid = .5*(upper+lower)
        assert upper<mid<lower
        worst = min(min(sum(v>mid) for v in q),min(sum(v<mid) for v in h))
        assert worst>=461
    return dict(metric=label,domain=domain,q_cap=qcap,halo_cap=hcap,
                all_pass=int(worst>=461),q_cut=upper,halo_cut=lower)
