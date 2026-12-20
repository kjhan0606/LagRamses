"""Mix intermediate and endpoint profiles with all earlier thresholds frozen."""
import csv
from itertools import product
import numpy as np

def read(path):
    with open(path+".csv") as f:
        return list(csv.DictReader(f))

def select(table,**conditions):
    row, = [r for r in table if all(r[k]==v for k,v in conditions.items())]
    return row

def blocks(x):
    # Combine the first three and last three independently, with 125 options each.
    triples = np.array(list(product(range(5),repeat=3)))
    by_half = [x[j: j+3][np.arange(3),triples].sum(axis=1) for j in (0,3)]
    for key,block in zip(triples,by_half[0],strict=True):
        values = block+by_half[1]
        region = np.vstack((np.all(key<3) & (triples<3).all(axis=1),
                            np.all(key>=3) & (triples>=3).all(axis=1)))
        yield values,np.vstack((region,~region.any(axis=0)))

rates, gravity = read("rates"),read("gravity")
lp = np.load("family.npz",allow_pickle=False)["lp"]
rows = []
for p,prior in enumerate(("constant_sfr_broad","broad_formed_mass")):
    args = dict(prior=prior,fit="three")
    cut = float(select(rates,**args,profiles="endpoints",calibration="simultaneous",gravity="Q")["cut"])
    # Derive the lower absolute-fit threshold from the physical endpoint library only.
    fields = lp[:,p,1]
    refs = np.full((2,512),np.inf)
    for k in product(range(3),repeat=6):
        logpdf = fields[np.arange(6),k,0,0,:,:512].sum(axis=0)
        refs = np.minimum(refs,np.stack([logpdf[g,:,g] for g in (0,1)]))
    floor = np.sort(refs,axis=1)[:,24]
    counts = np.zeros(3,int)
    yes = np.ones((3,2,512),bool)
    false = np.zeros_like(yes)
    full = np.ones((3,2,2,512),bool)
    preference = np.ones_like(full)
    failed = np.zeros_like(full)
    for x,mask in blocks(fields[:,:,:,:,:,512:]):
        # Independent expression for the two-term log of a mean, up to log 2.
        logmix = x.max(axis=-1)+np.log1p(np.exp(-np.abs(x[...,0]-x[...,1])))
        pass_cut = logmix[:,:,0]-logmix[:,:,1]>cut
        counts += mask.sum(axis=1)
        for j,ids in enumerate(mask):
            if not ids.any():
                continue
            yes[j] &= pass_cut[ids,0].all(axis=0)
            false[j] |= pass_cut[ids,1].any(axis=0)
            for g in (0,1):
                scores = x[ids,:,0,g]
                strong = scores[...,g]-scores[...,1-g]>=np.log(10.)
                poor = scores<floor
                full[j,:,g] &= (strong & ~poor[...,g] & poor[...,1-g]).all(axis=0)
                preference[j,:,g] &= strong.all(axis=0)
                failed[j,:,g] |= poor.all(axis=-1).any(axis=0)
    np.testing.assert_array_equal(counts,[729,64,14832])
    for j,label in enumerate(("endpoints","intermediate","mixed","union")):
        subset = [j] if j<3 else [0,1,2]
        for g,name in enumerate(("Q","NFW")):
            a = false[subset,g].any(axis=0)
            b = yes[subset,g].all(axis=0)
            if j<2:
                r = select(rates,**args,gravity=name,calibration="simultaneous",profiles=label)
                assert a.mean()==float(r["any_false"]) and b.mean()==float(r["all_power"])
            for t,curve in enumerate(("physical","smooth")):
                ok = full[subset,t,g].all(axis=0)
                strong = preference[subset,t,g].all(axis=0)
                both = failed[subset,t,g].any(axis=0)
                if j<2:
                    r = select(gravity,**args,gravity=name,curve=curve,profiles=label)
                    assert ok.mean()==float(r["all_supported"])
                    assert strong.mean()==float(r["all_strong"])
                    assert both.mean()==float(r["any_both_failed"])
                rows.append(dict(prior=prior,profiles=label,assignments=counts[subset].sum(),
                                 gravity=name,curve=curve,n=512,structure=(a if t else b).sum(),
                                 strong=strong.sum(),supported=ok.sum(),both_failed=both.sum(),
                                 new_false=(a & ~false[0,g]).sum(),lost_power=(~b & yes[0,g]).sum()))
with open("union.csv","x",newline="") as f:
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print("HI_UNION_VERIFIED")
