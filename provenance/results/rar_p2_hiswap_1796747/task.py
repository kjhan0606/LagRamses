"""Swap only mock emissivity inside a beam, with all six fields always in the survey."""
import csv
import math
import numpy as np
from scipy.special import logsumexp


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def contrast(x):
    # (..., truth, fit, injected gravity, survey, fitted gravity)
    a = logsumexp(x,axis=-1)
    return a[...,0,:,:]-a[...,1,:,:]


def shapley(v):
    """Average paired changes over all orders of the six substitutions."""
    assert v.shape[0] == 64
    phi = []
    for i in range(6):
        j = np.array([k for k in range(64) if not k & (1<<i)])
        w = np.array([1./(6*math.comb(5,int(k).bit_count())) for k in j])
        np.testing.assert_allclose(w.sum(),1.)
        phi.append(np.tensordot(w, v[j+(1<<i)]-v[j], axes=1))
    phi = np.stack(phi)
    np.testing.assert_allclose(phi.sum(axis=0), v[-1]-v[0], atol=1.e-11)
    return phi


priors = ["constant_sfr_broad","broad_formed_mass"]
names = {int(x["index"]):x["name"] for x in read("sites")}
source = read("rates")
lp = np.load("scores.npz",allow_pickle=False)["lp"][1:,:,2]
ends = np.load("original.npz",allow_pickle=False)["ends"][1:]
assert lp.shape == (6,2,4,2,2,2,512,2)
switch = ((np.arange(64)[:,None] >> np.arange(6)) & 1).astype(float)
rows, table = [], []
for p,prior in enumerate(priors):
    cal = contrast(lp[:,p,0].sum(axis=0))[1]
    extra = contrast(ends[:,p].sum(axis=0))[:,1]
    cut = np.sort(np.concatenate((cal[None],extra)),axis=-1)[:,:,487].max()
    base = lp[:,p,1]
    for t, iteration in [(2,1),(3,8)]:
        shift = lp[:,p,t]-base
        joint = base.sum(axis=0)[None]+np.tensordot(switch,shift,axes=1)
        score = contrast(joint)
        np.testing.assert_allclose(score[-1],contrast(lp[:,p,t].sum(axis=0)),atol=1.e-9)
        passed = (score>cut).astype(float)
        for j,n in [(0,0),(-1,iteration)]:
            row, = [v for v in source if v["sample"]=="primary" and v["method"]=="mixture"
                    and v["prior"]==prior and int(v["iterations"])==n]
            np.testing.assert_allclose(cut,float(row["limit"]),rtol=0,atol=1.e-10)
            assert passed[j,0].mean()==float(row["guard_power"])
            for g, column in enumerate(("guard_Q","guard_N")):
                assert passed[j,1,g].mean()==float(row[column])
        phi = shapley(passed)
        score_phi = shapley(score)
        for s,quantity in enumerate(("power","false")):
            for g,gravity in enumerate(("Q","NFW")):
                hit = passed[:,s,g]
                for k in range(64):
                    table.append(dict(prior=prior,iterations=iteration,quantity=quantity,
                                      gravity=gravity,mask=k,cut=cut,n=512,positive=int(hit[k].sum())))
                for i in range(6):
                    bit = 1<<i
                    effect = phi[i,s,g]
                    # Check whether marginalizing gravity matters for the score shift.
                    single = shift[i,s,0,g,:,g]-shift[i,s,1,g,:,g]
                    rows.append(dict(prior=prior,iterations=iteration,quantity=quantity,
                                     gravity=gravity,index=i+1,name=names[i+1],base=hit[0].mean(),
                                     all_changed=hit[-1].mean(),only_this=hit[bit].mean(),
                                     all_except_this=hit[63-bit].mean(),contribution=effect.mean(),
                                     conditional_mc_se=effect.std(ddof=1)/np.sqrt(512),
                                     mean_log_shift=score_phi[i,s,g].mean(),
                                     known_gravity_log_shift=single.mean()))
assert len(rows)==96 and len(table)==1024
write("swaps",table)
write("fields",rows)
print("PAIRED_HI_SWAPS_VERIFIED")
