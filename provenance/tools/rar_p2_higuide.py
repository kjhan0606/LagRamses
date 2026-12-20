"""Recalibrate the NFW score against smooth FIRE curves. Withhold each donor in turn."""
import csv
from concurrent.futures import ThreadPoolExecutor
import sys
import numpy as np
sys.path.insert(0,".")
from predict import write,predict

with open("rates.csv") as f:
    prev = list(csv.DictReader(f))
names = ("NFW","m11i","m11e")
def run(pc):
    tag = str(pc)+"_expanded"
    old = np.load("scores.npz",allow_pickle=False)
    src = np.load("centre.npz",allow_pickle=False)
    ids = old[tag+"_ids"]
    ix = np.searchsorted(src[str(pc)+"_ids"],ids)
    np.testing.assert_array_equal(src[str(pc)+"_ids"][ix],ids)
    x = src[str(pc)][ix]
    L = np.linalg.cholesky(src["C"])
    rng = np.random.default_rng(214331)
    noise = rng.normal(size=(2048,len(L)))@L.T
    sign = rng.choice([-1.,1.],(2048,1))
    w = np.linalg.inv(L).T
    keep = (ids>=1024)&(ids<1536)
    obs = (x[keep,4:,:3]*sign[ids[keep],None,None,:]+noise[ids[keep],None,None,:])@w
    lib = x[ids<1024][:,[0,1,4,5],:3]@w
    lp = np.stack([predict(lib[:,j],obs) for j in range(4)],axis=-1)
    null = (np.logaddexp(lp[...,0],lp[...,1])-np.logaddexp(lp[...,2],lp[...,3])).max(axis=2)
    np.testing.assert_allclose(null[:,:2],old[tag+"_null"],rtol=0,atol=1.e-8)
    test = old[tag+"_test"]
    assert test.shape==(428,10,5) and null.shape==(440,6)
    k = int(np.ceil(.95*(len(null)+1)))-1
    cuts = np.sort(null,axis=0)[k].reshape(3,2).max(axis=1)
    rng = np.random.default_rng(2026122119)
    a = rng.integers(len(null),size=(2000,len(null)))
    b = rng.integers(len(test),size=(2000,len(test)))
    samples = np.partition(null[a],k,axis=1)[:,k].reshape(-1,3,2).max(axis=2)
    rows = []
    for mode,use in (("NFW",[0]),("omit_i",[0,2]),("omit_e",[0,1]),("all",[0,1,2])):
        threshold = cuts[use].max()
        replicate = samples[:,use].max(axis=1)
        for j,name in enumerate(names):
            for g,side in enumerate(("Q","halo")):
                baseline, = [r for r in prev if r["pc"]==str(pc) and r["scope"]=="expanded"
                             and r["parent"]==name and r["side"]==side]
                control = test[:,4+2*j+g].max(axis=1)
                physical = test[:,0 if g==0 else j+1].min(axis=1)
                if mode=="NFW":
                    np.testing.assert_allclose(threshold,float(baseline["threshold"]),rtol=0,atol=1.e-8)
                    assert (control>threshold).sum()==int(baseline["false"])
                    assert (physical>threshold).sum()==int(baseline["power"])
                row = dict(pc=pc,calibration=mode,parent=name,included=int(j in use),side=side,
                           threshold=threshold,n=len(test))
                for metric,array in (("false",control),("power",physical)):
                    row[metric] = (array>threshold).sum()
                    lo,hi = np.quantile((array[b]>replicate[:,None]).mean(axis=1),[.025,.975])
                    row[metric+"_lo"],row[metric+"_hi"] = lo,hi
                rows.append(row)
    return rows,null

with ThreadPoolExecutor(max_workers=2) as workers:
    results = list(workers.map(run,[100,200]))
write("decisions",results[0][0]+results[1][0])
np.savez_compressed("calibrated.npz",pc100=results[0][1],pc200=results[1][1])
print("HI_GUIDE_VERIFIED")
