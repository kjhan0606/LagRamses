"""Spectral tests of QUMOND against mass-compatible halo profiles."""
import csv
import numpy as np
from scipy.special import logsumexp

def read(f):
    with open(f+".csv") as src:
        return list(csv.DictReader(src))

def write(f,rows):
    with open(f+".csv","x") as out:
        w = csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def density(obs, library):
    # Equal prior for either rotation sign. Keep the data norm for
    # the absolute goodness-of-fit test at fixed noise covariance.
    values = []
    for model in library:
        power = .5*((obs**2).sum(1)[:,None]+(model**2).sum(1))
        cross = obs@model.T
        values.append(logsumexp(np.logaddexp(cross,-cross)-power,axis=1)-np.log(2*len(model)))
    return np.array(values).T


def auc(positive,negative):
    # Compare independent draws only. Average the four combinations
    # of gravity labels. Neither label is observed by the classifier.
    assert positive.shape==negative.shape and positive.shape[0]==2
    n = positive.shape[1]
    matrix = np.zeros((n,n))
    for x in positive:
        for y in negative:
            matrix += .25*((x[:,None]>y)+.5*(x[:,None]==y))
    np.fill_diagonal(matrix,0.)
    return matrix.sum()/(n*(n-1))

# Check ties, orientation, and exclusion of shared draws.
u = np.tile([0.,2.],(2,1))
assert auc(u,u)==.5 and auc(u+5,u)==1. and auc(u-5,u)==0.
assert auc(u+.1,u)==.5

d = np.load("spectra.npz",allow_pickle=False)
models = list(d["models"])
pilot = {(r["sample"],r["feature"],r["fit"]):r for r in read("pilot")}
prior = {(r["sample"],r["feature"],r["held"]):r for r in read("prior") if r["truth"]==r["held"]}
summary,transfer,archive = [],[],{}
seen = set()
for item in read("pairs"):
    if item["score"]!="1":
        continue
    key = item["key"]
    field = int(key.split("_")[0])
    names = ["QUMOND","NFW",item["first"],item["second"]]
    group = [models.index(s) for s in names]
    raw,valid,signals,smooth,C = [d[key+"_"+k] for k in ("raw","valid","real","smooth","cov")]
    n = len(raw)
    assert n==2048 and len(np.unique(raw))==n
    mask = valid[group[2:]].all(axis=0)
    train,cal,test = (
        np.flatnonzero(mask & (np.arange(n)>=a) & (np.arange(n)<b)) for a,b in
        ((0,1024),(1024,1536),(1536,n)))
    assert [len(train),len(cal),len(test)]==[int(item[k]) for k in ("train","cal","test")]
    assert min(len(train),len(cal),len(test))>=40
    rng = np.random.default_rng(214330+field-4)
    noise = rng.normal(size=(n,len(C)))@np.linalg.cholesky(C).T
    sign = rng.choice([-1.,1.],(n,1))
    sample = "_".join(names[2:])
    label = key+"_"+sample
    print(label,len(test),flush=True)
    data = np.vstack([signals[group],*(smooth[g] for g in group[1:])])
    assert np.isfinite(data[:,mask]).all()
    common = {k:item[k] for k in ("key","name","pgc","satellite")}
    common.update(sample=sample,n=len(test))
    archive[label+"_test"] = raw[test]
    for feature,cols in (("moment",np.arange(0,len(C),7)),("lines",np.arange(len(C))),("outer",np.arange(7,len(C)))):
        inv = np.linalg.inv(np.linalg.cholesky(C[np.ix_(cols,cols)]))
        lib = data[:,train][:,:,cols]@inv.T
        def score(ii):
            y = (data[:,ii]*sign[ii]+noise[ii])[:,:,cols]@inv.T
            return density(y.reshape(-1,len(cols)),lib).reshape(len(data),len(ii),len(data))
        ref,obs = score(cal),score(test)
        assert np.isfinite(ref).all() and np.isfinite(obs).all()
        tag = label+"_"+feature
        common["feature"] = feature
        for j in range(1,4):
            ix = [0,j,2+2*j,3+2*j]
            def statistic(lp):
                block = lp[ix][:,:,ix]
                return logsumexp(block[:,:,:2],axis=2)-logsumexp(block[:,:,2:],axis=2)
            null = statistic(ref)[2:]
            scores = statistic(obs)
            cutoff = np.sort(null,axis=1)[:,int(np.ceil(.95*(len(cal)+1)))-1].max()
            win = scores>cutoff
            auc_value = auc(scores[:2],scores[2:])
            row = dict(**common,fit=names[j],detection=win[:2].mean(),false_alarm=win[2:].mean(),
                       auc=auc_value,full_Q=win[0].mean(),full_halo=win[1].mean(),
                       smooth_Q=win[2].mean(),smooth_halo=win[3].mean())
            if key=="4_constant_sfr_broad":
                old = pilot[sample,feature,names[j]]
                for col in ("detection","false_alarm"):
                    np.testing.assert_allclose(row[col],float(old[col]),atol=1.e-12)
                seen.add(tag+"_"+names[j])
            summary.append(row)
            archive[tag+"_"+names[j]] = scores
        for j in (2,3):
            other = 5-j
            def reject(g):
                rank = np.searchsorted(np.sort(ref[g,:,g]),obs[j,:,g],side="right")
                return (1+rank)/(len(cal)+1)<=.05
            # Reject the three available families independently.
            both = reject(0)&reject(1)
            none = both&reject(other)
            ratio = obs[j,:,0]-(np.logaddexp(obs[j,:,1],obs[j,:,other])-np.log(2.))
            row = dict(**common,held=names[j],added=names[other],fail_Q_NFW=both.mean(),
                       fail_all=none.mean(),rescued=(both&~none).mean(),reject_self=reject(j).mean(),
                       strong_Q_mix=(ratio>=np.log(10.)).mean(),strong_mix_Q=(ratio<=-np.log(10.)).mean(),
                       strong_Q_accepted=((ratio>=np.log(10.))&~reject(0)).mean())
            if key=="4_constant_sfr_broad":
                old = prior[sample,feature,names[j]]
                for col in ("fail_Q_NFW","fail_all","reject_self","strong_Q_mix","strong_mix_Q"):
                    np.testing.assert_allclose(row[col],float(old[col]),atol=1.e-12)
            transfer.append(row)
assert len(seen)==27
write("summary",summary)
write("transfer",transfer)
np.savez_compressed("stats.npz",**archive)
print("HALO_SCORES_VERIFIED")
