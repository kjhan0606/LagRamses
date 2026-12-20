"""How often does fitting NFW mistake a smooth FIRE contrast for resolved structure?"""
import csv
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.special import logsumexp

def write(file,rows):
    with open(file+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def predict(lib,obs):
    # Equal orientation weights. Keep the data norm for absolute fit.
    x = obs.reshape(-1,obs.shape[-1])
    models = lib.reshape(-1,x.shape[1])
    power = .5*(models*models).sum(axis=1)
    result = np.empty(len(x))
    for start in range(0,len(x),384):
        y = x[start:start+384]
        cross = y@models.T
        logs = np.logaddexp(logsumexp(cross-power,axis=1),logsumexp(-cross-power,axis=1))
        result[start:start+len(y)] = logs-np.log(2*len(models))-.5*(y*y).sum(axis=1)
    # Independent check by direct squared distances, including both signs.
    z = np.concatenate([models,-models])
    for j in [0,len(x)//2,-1]:
        want = logsumexp(-.5*np.sum((z-x[j])**2,axis=1))-np.log(len(z))
        np.testing.assert_allclose(result[j],want,rtol=0,atol=1.e-8)
    return result.reshape(obs.shape[:-1])

def score(row):
    i,prior,donor = int(row["index"]),row["prior"],row["halo"]
    key = f"{i}_{prior}"
    tag = key+"_"+donor
    with np.load("halo.npz",allow_pickle=False) as src:
        ids,raw,fire,C = [src[k] for k in (tag+"_ix",key+"_raw",tag,key+"_C")]
        nfw = src[key][:,ids].transpose(1,0,2,3)
    with np.load("screened.npz") as sky,np.load("conditional.npz") as ring,np.load("mixtures.npz") as free:
        ann = ring[key]
        val = [sky[key],ann[1],free[key+"_8"],ann[0],free[key+"_1"]]
        both = np.stack([a.reshape(2,2,2048,-1)[:,:,ids] for a in val],axis=3).transpose(2,0,1,3,4)
    np.testing.assert_array_equal(both[:,0],nfw)
    np.testing.assert_allclose(fire[:,0,0],nfw[:,0],atol=1.e-8,rtol=0)
    assert np.all(np.diff(ids)>0) and len(np.unique(raw[ids]))==len(ids)
    train,cal,test = [int(row[k]) for k in ("train","cal","test")]
    assert train+cal+test==len(ids) and min(train,cal,test)>=40
    assert train==(ids<1024).sum() and test==(ids>=1536).sum()
    # Data labels: physical Q, physical halo, smooth Q, smooth halo.
    datasets = np.stack((both,fire)).reshape(2,len(ids),4,5,len(C))
    W = np.linalg.inv(np.linalg.cholesky(C)).T
    np.testing.assert_allclose(W.T@C@W,np.eye(len(C)),atol=1.e-9)
    rng = np.random.default_rng(214330+i-4)
    noise = rng.normal(size=(2048,len(C)))@np.linalg.cholesky(C).T
    sign = rng.choice([-1.,1.],(2048,1))
    u = ids[train:]
    obs = (datasets[:,train:]*sign[u,None,None,:]+noise[u,None,None,:])@W
    libs = datasets[:,:train,:,:3]@W
    rows,archive = [],{tag+"_raw":raw[ids]}
    for m,fit in enumerate(("NFW",donor)):
        # Both fits get exactly the same mass, radius and streaming cuts.
        # Reuse QUMOND separately checked above for both experiments.
        y = obs[m,:cal,2:,:3]
        samples = np.concatenate([y.reshape(-1,len(C)), obs[m,cal:].reshape(-1,len(C)),
                                  obs[1,cal:].reshape(-1,len(C))] if m==0 else
                                 [y.reshape(-1,len(C)),obs[m,cal:].reshape(-1,len(C))])
        values = np.stack([predict(libs[m,:,j],samples) for j in range(4)],axis=-1)
        assert np.isfinite(values).all()
        def contrast(x):
            return np.logaddexp(x[...,0],x[...,1])-np.logaddexp(x[...,2],x[...,3])
        calibration = values[:cal*6].reshape(cal,2,3,4)
        null = contrast(calibration).max(axis=2)
        k = int(np.ceil(.95*(cal+1)))-1
        cut = np.sort(null,axis=0)[k].max()
        assert ((null>cut).mean(axis=0)<=.05).all()
        archive[tag+"_"+fit+"_null"] = null
        quality = np.stack([np.sort(calibration[:,j,:,2+j].min(axis=1)) for j in range(2)])
        for case,suffix in enumerate((["NFW",donor] if m==0 else [donor])):
            a = cal*6+case*test*20
            lp = values[a:a+test*20].reshape(test,4,5,4)
            delta = contrast(lp)
            accept = np.stack([(1+np.searchsorted(quality[j],lp[:,:, :,j+2],side="right"))/(cal+1)>.05
                               for j in range(2)],axis=-1)
            archive[tag+"_"+fit+"_"+suffix+"_delta"] = delta
            archive[tag+"_"+fit+"_"+suffix+"_ok"] = accept
            for t,label in enumerate(("Q","halo")):
                hit = delta[:,t]>cut
                false = delta[:,t+2]>cut
                missed = ~accept[:,t+2].any(axis=-1)
                rows.append(dict(index=i,name=row["name"],prior=prior,donor=donor,fit=fit,
                    pair=suffix,side=label,train=train,cal=cal,n=test,cut=cut,
                    physical_all=hit.all(axis=1).sum(),physical_base=hit[:,0].sum(),
                    smooth_any=false.any(axis=1).sum(),smooth_base=false[:,0].sum(),
                    smooth_unfit=missed.any(axis=1).sum(),false_unfit=(false & missed).any(axis=1).sum(),
                    false_accepted=(false & ~missed).any(axis=1).sum()))
    print(tag,train,cal,test,flush=True)
    return rows,archive

with open("support.csv") as f:
    todo = [r for r in csv.DictReader(f) if r["qualified"]=="1"]
result,archive = [],{}
with ThreadPoolExecutor(max_workers=2) as workers:
    for rows,data in workers.map(score,todo):
        result.extend(rows)
        assert not set(archive).intersection(data)
        archive.update(data)
assert len(result)==len(todo)*6 and len(todo)>0
write("rates",result)
np.savez_compressed("delta.npz",**archive)
print("HI_TRANSFER_VERIFIED")
