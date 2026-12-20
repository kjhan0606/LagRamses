"""Central velocity extension and sample composition in J124531."""
import csv
import sys
import numpy as np

sys.path.insert(0,".")
from predict import predict,write

bank = np.load("spectra.npz",allow_pickle=False)
core = np.load("centre.npz",allow_pickle=False)
key = "5_constant_sfr_broad_"
models = list(bank["models"])
group = [models.index(s) for s in ("QUMOND","NFW","m11i","m11e")]
raw,valid,signal,C = [bank[key+k] for k in ("raw","valid","real","cov")]
np.testing.assert_array_equal(C,core["C"])
np.testing.assert_array_equal(raw,core["raw"])
ids = core["strict"]
np.testing.assert_array_equal(ids,np.flatnonzero(valid[group[2:]].all(axis=0)))
assert np.all(core["sigma"][ids]==7.)
assert len(np.unique(raw))==2048
with open("baseline.csv") as f:
    previous = [r for r in csv.DictReader(f) if r["key"]+"_"==key and
                r["sample"]=="m11i_m11e" and r["held"]=="m11e"]
assert len(previous)==3
L = np.linalg.cholesky(C)
rows,checks = [],[]
def compare(pc,selection,values,slots):
    print(pc,selection,len(slots),flush=True)
    assert (np.diff(slots)>0).all()
    train = np.flatnonzero(slots<1024)
    cal = np.flatnonzero((slots>=1024)&(slots<1536))
    test = np.flatnonzero(slots>=1536)
    assert min(map(len,(train,cal,test)))>=40
    assert np.isfinite(values).all()
    assert values.shape==(4,len(slots),21)
    for feature,cols in (("lines",np.arange(21)),("outer",np.arange(7,21))):
        inv = np.linalg.inv(np.linalg.cholesky(C[np.ix_(cols,cols)]))
        templates = values[:,train][:,:,cols]@inv.T
        for trial in range(17):
            seed = 214331 if trial==0 else 912000+trial
            rng = np.random.default_rng(seed)
            noise = rng.normal(size=(2048,21))@L.T
            sign = rng.choice([-1.,1.],(2048,1))
            def obs(k,idx):
                return ((values[k,idx]*sign[slots[idx]]+noise[slots[idx]])[:,cols])@inv.T
            null = np.sort(predict(templates[0],obs(0,cal)))
            y = np.stack([obs(k,test) for k in (0,3)])
            q,n,i,e = [predict(m,y) for m in templates]
            ok = (1+np.searchsorted(null,q[1],side="right"))/(1+len(cal))>.05
            for w in (0.,.01,.25):
                alt = np.logaddexp(n+np.log(.5),i+np.log(.5-w))
                if w>0.:
                    alt = np.logaddexp(alt,e+np.log(w))
                power,false = q-alt>=np.log(10.)
                if trial==0:
                    if pc==0 and w==0:
                        old, = [r for r in previous if r["feature"]==feature]
                        np.testing.assert_allclose([false.mean(),(false&ok).mean()],
                            [float(old["strong_Q_mix"]),float(old["strong_Q_accepted"])],atol=1.e-12)
                        checks.append(dict(feature=feature,n=len(test),false=false.sum(),accepted=(false&ok).sum()))
                    continue
                for s in ([0,7,10,13] if selection=="all" else [0]):
                    use = core["sigma"][slots[test]]==s if s else np.ones(len(test),bool)
                    assert use.any()
                    rows.append(dict(pc=pc,selection=selection,feature=feature,weight=w,sigma=s,
                        seed=seed,n=use.sum(),false_Q=false[use].mean(),power=power[use].mean(),
                        accepted=(false&ok)[use].mean()))

compare(0,"strict",signal[group][:,ids],ids)
for pc in ("100","200"):
    ix = core[pc+"_ids"]
    np.testing.assert_array_equal(ix,core["eligible"])
    # Operator zero is the original conditional brightness map.
    curves = core[pc][:,:4,0,:].transpose(1,0,2)
    np.testing.assert_array_equal(ix[np.searchsorted(ix,ids)],ids)
    compare(int(pc),"strict",curves[:,np.searchsorted(ix,ids)],ids)
    compare(int(pc),"all",curves,ix)

assert len(checks)==2
out = []
keys = ("pc","selection","feature","weight","sigma","n")
def label(r):
    return tuple(r[k] for k in keys)
for tag in dict.fromkeys(map(label,rows)):
    group_rows = [r for r in rows if label(r)==tag]
    assert len(group_rows)==16
    record = dict(zip(keys,tag))
    for k in ("false_Q","power","accepted"):
        rates = [r[k] for r in group_rows]
        record[k] = np.mean(rates)
        record[k+"_min"],record[k+"_max"] = min(rates),max(rates)
    out.append(record)
write("rates",out)
write("trials",rows)
write("verification",checks)
print("HALO_CORE_VERIFIED")
