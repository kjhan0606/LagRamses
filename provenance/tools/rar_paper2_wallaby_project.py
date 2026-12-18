"""Project smooth streaming-velocity templates out of the measured ring dipoles."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.special import logsumexp
import rar_paper2_wallaby_mock_velocity as m

def projection(field,cov,method):
    nr=len(cov)
    inv=np.linalg.solve(np.linalg.cholesky(cov),np.eye(nr))
    if method=="full":
        return inv
    r=field["radius"]/field["beam"]
    c=field["cosine"]*np.sqrt(1-field["q"]**2)
    # Additive streaming speeds, before convolution and after pressure support.
    if method=="linear":
        u,v=np.ones_like(r),r-nr/2
    elif method=="knots":
        nodes=np.arange(nr)+.5
        u=np.minimum(2*r,1.)
        v=np.interp(r,np.r_[0.,nodes],np.r_[0.,nodes-nr/2])
    else:
        raise ValueError(method)
    basis=c[:,None]*np.column_stack([u,v])
    design=field["adjoint"]@basis
    for col,expected in zip(basis.T,design.T):
        direct=field["convolve_emission"](col)
        np.testing.assert_allclose((direct*field["weights"]).sum(axis=(1,2)),expected,atol=1e-10)
    white=inv@design
    assert np.linalg.matrix_rank(white)==2 and nr>2
    q=np.linalg.qr(white,mode="complete")[0]
    proj=q[:,2:].T@inv
    np.testing.assert_allclose(proj@design,0.,atol=1e-12)
    np.testing.assert_allclose(proj@cov@proj.T,np.eye(nr-2),atol=1e-12)
    return proj

def evaluate(records,mode,method,*,group_logs=None):
    n=m.REFERENCE_COUNT
    rng=np.random.default_rng(20261221)
    logs=np.zeros((2,2,2,2,n))
    labels=sorted({r[0] for r in records})
    assert len(labels)==5
    for group in labels:
        idx=n+rng.permutation(n)
        likelihood=np.zeros((2,2,2,2,n,n))
        for label,models,noise,transforms in records:
            if label!=group:
                continue
            cov=noise[mode]
            proj=transforms[mode,method]
            unit=np.eye(len(proj))
            for truth in range(2):
                sign=rng.choice([-1,1],size=(n,1))
                eps=rng.standard_normal((n,len(cov)))@np.linalg.cholesky(cov).T
                for p in range(2):
                    raw=models[p,truth,idx]*sign+eps
                    obs=raw@proj.T
                    for a in range(2):
                        for b in range(2):
                            ref=models[a,b,:n]
                            value=m.loglikelihood(obs,ref@proj.T,unit)
                            if method=="full":
                                # Convert whitened densities back to the input measure.
                                raw_log=value[:5]+np.linalg.slogdet(proj)[1]
                                np.testing.assert_allclose(raw_log,m.loglikelihood(raw[:5],ref,cov),rtol=1e-12,atol=1e-9)
                            likelihood[p,a,truth,b]+=value
        contribution=logsumexp(likelihood,axis=-1)-np.log(n)
        if group_logs is not None:
            group_logs[group]=contribution
        logs+=contribution
    yield from summarize(logs,mode,method)

def summarize(logs,mode,method):
    n=m.REFERENCE_COUNT
    assert np.isfinite(logs).all()
    for p,prior in enumerate(m.PRIORS):
        mix=logsumexp(logs[p],axis=0)-np.log(2)
        for assumed,ll in zip((*m.PRIORS,"equal_mixture"),(*logs[p],mix),strict=True):
            for j,truth in enumerate(("qumond","nfw")):
                margin=ll[j,j]-ll[j,1-j]
                assert not np.any(margin==0)
                yield dict(noise=mode,method=method,input_prior=prior,assumed_prior=assumed,
                           truth=truth,draws=n,correct=int(sum(margin>0)),median_log_ratio=np.median(margin))

def main(candidates,profiles,fits,mom,chan,groups,mom_dir,chan_dir):
    def lookup(path):
        return {r["name"]:r for r in m.read(path)}
    group=lookup(groups)
    geometry={r["name"]:r for r in m.read(fits) if r["variant"]=="r_outer"}
    previous=np.load("dipole_predictions.npz")
    names=[]
    records=[]
    matrices={}
    for i,source in enumerate(m.read(candidates)):
        if float(source["qflag"])!=0:
            continue
        name=source["name"]
        names.append(name)
        data=m.read_maps(source,lookup(mom),lookup(chan),mom_dir,chan_dir)
        gas=[r for r in m.read(profiles) if r["name"]==name and r["variant"]=="nominal"]
        field=m.spatial_setup(source,data,geometry[name],gas)
        models=np.array([[previous[f"candidate{i}_{p}_{b}"] for b in ("qumond","nfw")] for p in m.PRIORS])
        assert models.shape==(2,2,2*m.REFERENCE_COUNT,len(field["weights"]))
        noise={k:previous[f"candidate{i}_{k}_covariance"] for k in m.NOISE_MODELS}
        transforms={(k,t):projection(field,c,t) for k,c in noise.items() for t in ("full","linear","knots")}
        records.append((group[name]["group_pgc"],models,noise,transforms))
        matrices[name]={k+"/"+t:v.tolist() for (k,t),v in transforms.items()}
    assert len(names)==6 and names==json.loads(Path("contract.json").read_text())["sample"]
    Path("transforms.json").write_text(json.dumps(matrices,indent=2,allow_nan=False)+"\n")
    rows=[]
    for mode in m.NOISE_MODELS:
        for method in ("full","linear","knots"):
            rows.extend(evaluate(records,mode,method))
            print(mode,method,flush=True)
    assert len(rows)==72
    m.write("scores.csv",rows)

if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
