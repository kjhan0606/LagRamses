"""Compare the Newtonian vector fields at the matched late positions."""
import json
from pathlib import Path
import numpy as np
from peak_z9_gravity import fields, sphere, N, EPOCH


def boost(g):
    # Input units are 10^-12 m s^-2.
    norm = np.linalg.norm(g, axis=-1, keepdims=True)
    yinv = np.divide(120., norm, out=np.zeros_like(norm), where=norm>0)
    return g*(.5 + np.sqrt(.25 + yinv))


def project(g, dx):
    return -np.mean((g*dx).sum(2), axis=1)/np.sqrt((dx*dx).sum(1).mean())


def measure(fs, p, r):
    dx = sphere(r)
    rows = []
    for start in range(0,len(p),128):
        idx = (slice(None),)+tuple(((p[start:start+128,None]+dx)%N).transpose(2,0,1))
        def get(name):
            return fs[name][idx].transpose(1,2,0)*1.e12
        g = get("gas")
        mean = g.mean(1,keepdims=True)
        rest = g-mean
        np.testing.assert_allclose(project(g,dx),project(rest,dx),atol=1.e-12,rtol=1.e-12)
        rms = np.sqrt((rest*rest).sum(2).mean(1))
        rows.append(np.column_stack((project(g,dx),project(get("qumond"),dx),
                     np.linalg.norm(mean[:,0],axis=1),rms,
                     project(boost(g),dx),project(boost(rest),dx))))
    return np.concatenate(rows)


def rms(x):
    return np.sqrt(np.mean(x*x))


def assess(use):
    results = dict(n=int(use.sum()), forward=int(sum(use & forward)), reverse=int(sum(use & reverse)))
    if not use.any():
        return results
    for j,k in enumerate(("bulk","internal"),2):
        results[k+"_ratio_q_over_l"] = np.median(q[use,:,j]/l[use,:,j],axis=0).tolist()
        results[k+"_q_larger_both"] = int(np.sum((q[use,:,j]>l[use,:,j]).all(1)))
    for model, data in (("l",l),("q",q)):
        x = data[use]
        results[model] = dict(median_bulk=np.median(x[:,:,2],axis=0).tolist(),
                              median_internal=np.median(x[:,:,3],axis=0).tolist(),
                              median_relative_rms=np.median(x[:,:,3]/x[:,:,2],axis=0).tolist(),
                              relative_error_full=rms(x[:,:,4]-x[:,:,1])/rms(x[:,:,1]),
                              relative_error_centred=rms(x[:,:,5]-x[:,:,1])/rms(x[:,:,1]))
    for method, j in (("full",4),("centred",5)):
        a = (l[use,:,j]>ll[use]).all(1) & (q[use,:,j]<ql[use]).all(1)
        results[method+"_forward"] = int(a.sum())
        results[method+"_forward_overlap"] = int((a & forward[use]).sum())
    return results


np.testing.assert_array_equal(boost(np.zeros((3,3))),np.zeros((3,3)))
np.testing.assert_allclose(boost(np.array([[60.,0.,0.]])),[[120.,0.,0.]])
with np.load("matches.npz", allow_pickle=False) as f:
    xyz, v, nearest = f["xyz"],f["values"],f["nearest"]
assert v.shape == (11137,2,6) and np.isfinite(v).all()
assert (v[:,:,:2]>0).all() and (abs(np.log10(v[:,:,0]/v[:,:,1]))<=.03).all()
nl,nq,ll,ql,lq,qq = v.transpose(2,0,1)
np.testing.assert_allclose(ll-nl,ql-nq,atol=1.e-11)
out = {}
measured = {}
for model,ref in (("l",(nl,lq)),("q",(nq,qq))):
    rho, fs, meta = fields(model,EPOCH)
    out[model] = meta
    x = np.stack([measure(fs,xyz,r) for r in (2,4)],axis=1)
    assert np.isfinite(x).all() and (x[:,:,2:4]>0).all()
    np.testing.assert_allclose(x[:,:,:2],np.stack(ref,axis=2),rtol=1.e-10,atol=1.e-11)
    measured[model] = x
    del rho, fs
l, q = measured["l"], measured["q"]
valid = (v>0).all(axis=(1,2))
forward = (lq>ll).all(1) & (qq<ql).all(1)
reverse = (lq<ll).all(1) & (qq>ql).all(1)
reversal = forward | reverse
assert (valid.sum(),(valid & forward).sum(),(valid & reverse).sum()) == (11064,7494,27)
sets = dict(all=valid, isolated=valid & (nearest>8), reversal=valid & reversal,
            no_reversal=valid & ~reversal)
for dex in (.03,.10):
    bulk, internal = (np.max(abs(np.log10(q[:,:,j]/l[:,:,j])),axis=1) <= dex for j in (2,3))
    sets[f"bulk_{dex}"] = valid & bulk
    sets[f"internal_{dex}"] = valid & internal
    sets[f"both_{dex}"] = valid & bulk & internal
out.update(samples={name:assess(use) for name,use in sets.items()},
           columns=["Newtonian gas","QUMOND","bulk magnitude","internal rms",
                    "algebraic full","algebraic centred"],units="1e-12 m s^-2")
np.savez_compressed("vectors.npz", xyz=xyz, l=l,q=q,valid=valid,forward=forward,reverse=reverse)
print(json.dumps(out,indent=2,allow_nan=False))
