"""Compare the two-tag live-source restart against the uninterrupted branch."""
from pathlib import Path
import sys
import json
import h5py
import numpy as np

def read(run,step):
    return h5py.File(f"{run}/output_{step:05}/data_{step:05}.h5")

def attr(group,key):
    return np.asarray(group.attrs[key]).item()

def check(s,step):
    h=s["header"]
    assert attr(h,"qumond_source_mode")==127 and attr(h,"qumond_birth_level")==5
    assert attr(h,"nstep_coarse")==step and attr(h,"qumond_source_generation")==step
    assert attr(s["sinks"],"nsink")>=2
    ids=s["particles/identity"][:]
    assert (ids>0).any()
    tags=[]
    for name,group in s["hydro"].items():
        if int(name.split("_")[1])<3: continue
        leaf=s["amr"][name]["son_flag"][:]==0
        if not leaf.any(): continue
        rho=group["uold_1"][:][leaf]
        assert rho.min()>0
        tags.append(np.stack([group[f"uold_{j}"][:][leaf]/rho for j in (18,19)]))
    tags=np.hstack(tags)
    assert np.isfinite(tags).all() and np.all(tags>=-1e-10) and np.all(tags<=1+1e-10)
    assert np.ptp(tags[0])>0 and tags[1].min()<.5<tags[1].max()
    return dict(aexp=attr(h,"aexp"),stars=int((ids>0).sum()),sink=float(s["sinks/msink"][:].sum()),
                tag_min=tags.min(1).tolist(),tag_max=tags.max(1).tolist())

def error(a,b):
    assert a.shape==b.shape and a.size and np.isfinite([a,b]).all()
    return float(np.max(abs(a-b))/max(np.max(abs(a)),1e-30))

control = sys.argv[1] if len(sys.argv)==2 else "resume"
with read("continuous",1) as c,read("continuous",2) as a,read(control,2) as b:
    results=[check(s,k) for s,k in ((c,4),(a,8),(b,8))]
    assert results[1]["sink"]>results[0]["sink"]
    for key in ("time","aexp","qumond_proper_time"):
        np.testing.assert_allclose(attr(a["header"],key),attr(b["header"],key),rtol=1e-12)
    for cat in ("hydro","gravity","amr"):
        assert set(a[cat])==set(b[cat])
    errors={}
    for name in a["hydro"]:
        amr=[s["amr"][name] for s in (a,b)]
        order=[np.lexsort([m[f"xg_{i}"][:] for i in (3,2,1)]) for m in amr]
        if len(order[0])==0:
            assert not len(order[1])
            continue
        for key in ("xg_1","xg_2","xg_3","son_flag"):
            np.testing.assert_array_equal(*(m[key][:].reshape(len(o),-1)[o] for m,o in zip(amr,order)))
        for cat,fields in (("hydro",[f"uold_{i}" for i in range(1,20)]),("gravity",["phi","f_1","f_2","f_3"])):
            for key in fields:
                val=error(*(s[cat][name][key][:].reshape(-1,8)[o] for s,o in zip((a,b),order)))
                errors[key]=max(errors.get(key,0.),val)
    p=[s["particles"] for s in (a,b)]
    idx=[np.flatnonzero(t["identity"][:]>0) for t in p]
    idx=[o[np.argsort(t["identity"][:][o])] for t,o in zip(p,idx)]
    for key in ("identity","ptypep","tpp","indtab","mp0"):
        np.testing.assert_array_equal(*(t[key][:][o] for t,o in zip(p,idx)))
    for key in ("x_1","x_2","x_3","v_1","v_2","v_3","mass","metallicity"):
        errors["star_"+key]=error(*(t[key][:][o] for t,o in zip(p,idx)))
    for key in a["sinks"]:
        x,y=a["sinks"][key][:],b["sinks"][key][:]
        if x.dtype.kind in "iu": np.testing.assert_array_equal(x,y)
        else: errors["sink_"+key]=error(x,y)
    print(json.dumps(dict(steps=results,relative_errors=errors),indent=2,allow_nan=False),flush=True)
    for key,val in errors.items():
        assert val <= (1e-6 if key in ("phi","f_1","f_2","f_3") else 5e-8),(key,val)
