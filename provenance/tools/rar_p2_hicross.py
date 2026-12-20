"""Separate changing the inner velocity model from changing the selected J124531 draws."""
import sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0,".")
from predict import predict, write
def load(name):
    return np.load(name+".npz",allow_pickle=False)

src,old,sky,ring,free = map(load,("centre","halo","screened","conditional","mixtures"))
strict = src["strict"]
allids = np.intersect1d(src["100_ids"],src["200_ids"])
assert np.isin(strict,allids).all()
key = "5_constant_sfr_broad"
np.testing.assert_array_equal(src["raw"],old[key+"_raw"])
C = src["C"]
W = np.linalg.inv(np.linalg.cholesky(C)).T
np.testing.assert_allclose(W.T@C@W,np.eye(len(C)),atol=1.e-9)
rng = np.random.default_rng(214331)
noise = rng.normal(size=(2048,len(C)))@np.linalg.cholesky(C).T
sign = rng.choice([-1.,1.],(2048,1))

def original():
    models = [sky[key],ring[key][1],free[key+"_8"],ring[key][0],free[key+"_1"]]
    nfw = np.stack([a.reshape(2,2,2048,-1)[:,:,strict] for a in models],axis=3).transpose(2,0,1,3,4)
    pieces = [nfw[:,0],nfw[:,1]]
    for halo in ("m11i","m11e"):
        t = key+"_"+halo
        a = old[t][np.searchsorted(old[t+"_ix"],strict)]
        np.testing.assert_allclose(a[:,0,0],nfw[:,0,0],atol=1.e-8,rtol=0)
        pieces.extend([a[:,0,1:2],a[:,1]])
    return np.concatenate([pieces[j] for j in (0,2,4,1,3,5)],axis=1)

def run(params):
    pc,scope,ids,data = params
    it,ic,iv = [np.flatnonzero(mask) for mask in (ids<1024,(ids>=1024)&(ids<1536),ids>=1536)]
    assert min(len(it),len(ic),len(iv))>=40
    y = (data*sign[ids,None,None,:]+noise[ids,None,None,:])@W
    # Training templates are identical for all injected parents.
    models = data[it][:,[0,1,4,5],:3]@W
    x = np.concatenate([y[ic][:,4:6,:3].reshape(-1,len(C)),y[iv].reshape(-1,len(C))])
    lp = np.stack([predict(models[:,j],x) for j in range(4)],axis=1)
    assert np.isfinite(lp).all()
    delta = np.logaddexp(lp[:,0],lp[:,1])-np.logaddexp(lp[:,2],lp[:,3])
    null = delta[:6*len(ic)].reshape(len(ic),2,3).max(axis=-1)
    test = delta[6*len(ic):].reshape(len(iv),10,5)
    k = int(np.ceil(.95*(len(ic)+1)))-1
    cut = np.sort(null,axis=0)[k].max()
    assert ((null>cut).mean(axis=0)<=.05).all()
    rnd = np.random.default_rng(308514)
    c = rnd.integers(len(ic),size=(2000,len(ic)))
    v = rnd.integers(len(iv),size=(2000,len(iv)))
    cutoff = np.partition(null[c],k,axis=1)[:,k].max(axis=1)
    rates = []
    for j,parent in enumerate(("NFW","m11i","m11e")):
        for side,label in enumerate(("Q","halo")):
            physical = test[:,0 if side==0 else j+1].min(axis=1)
            smooth = test[:,4+2*j+side].max(axis=1)
            base = test[:,4+side].max(axis=1)
            adverse = smooth[v]>cutoff[:,None]
            diff = adverse.mean(axis=1)-(base[v]>cutoff[:,None]).mean(axis=1)
            lo,hi = np.quantile(diff,[.025,.975])
            rates.append(dict(pc=pc,scope=scope,parent=parent,side=label,train=len(it),cal=len(ic),
                              n=len(iv),threshold=cut,power=(physical>cut).sum(),false=(smooth>cut).sum(),
                              diff=(smooth>cut).mean()-(base>cut).mean(),lo=lo,hi=hi))
    tag = str(pc)+"_"+scope
    print(tag,len(ids),flush=True)
    return rates,{tag+"_test":test,tag+"_null":null,tag+"_ids":ids}

tasks = [(0,"strict",strict,original())]
for pc in (100,200):
    data = src[str(pc)]
    for scope,ids in (("strict",strict),("expanded",allids)):
        ix = np.searchsorted(src[str(pc)+"_ids"],ids)
        np.testing.assert_array_equal(src[str(pc)+"_ids"][ix],ids)
        tasks.append((pc,scope,ids,data[ix]))
rows,archive = [],{}
with ThreadPoolExecutor(max_workers=2) as workers:
    for new,values in workers.map(run,tasks):
        rows.extend(new)
        archive.update(values)
assert len(rows)==30
write("rates",rows)
np.savez_compressed("scores.npz",**archive)
print("CENTRE_CROSS_VERIFIED")
