"""Sensitivity of J124531 recovery to the within-annulus mass profile."""
import sys
import numpy as np
sys.path.insert(0,".")
from rings import (load,ids,C,models,raw,d,radius,r0,view,slope,adj,dv,beam,
                   offset,sig,half,grid,tables,KPC,ARCSEC,vc2,ref,stats,read,write)
from predict import predict

force = load("forces")
x = force["radius"]
test = ids>=1536
train = ids<1024
data,profiles = {},[]
for tag in ("fine_constant","fine_grid","fine_area","base_constant","base_grid","base_area"):
    print(tag,flush=True)
    b,q = [np.interp(r0,np.r_[0.,x],np.r_[0.,a])*KPC/1.e6 for a in force[tag]]
    values = np.empty((4,len(ids),len(C)))
    r = d[ids,None]*beam*1.e3/ARCSEC
    for k in range(7,192,8):
        b0,q0 = force[tag][:,k]
        v = np.sqrt(vc2(r[test]*x[k],b0*KPC/1.e6,q0*KPC/1.e6,ids[test])[:,:,0])
        row = dict(tag=tag,beams=x[k],gbar=b0,gQ=q0)
        for j,m in enumerate(models):
            stats(row,m,v[j])
            stats(row,m+"_minus_e",v[j]-v[-1])
        profiles.append(row)
    for z,t in enumerate(ids):
        r = d[t]*radius*1.e3/ARCSEC
        keep = r>=.1
        first = np.argmin(np.where(keep,r,np.inf))
        v2 = vc2(r[None],b,q,[t])[:,0,:]+sig[t]**2*slope
        assert v2[:,keep].min()>0,(tag,t,v2[:,keep].min())
        v = np.empty_like(v2)
        v[:,keep] = np.sqrt(v2[:,keep])
        v[:,~keep] = v[:,first,None]*(r[~keep]/r[first])
        los = v*view+offset[t]
        assert abs(los).max()+6*sig[t]+2*dv<=half
        j = np.floor((los-grid[0])/.125).astype(int)
        assert j.min()>=0 and j.max()+1<len(grid)
        table = tables[sig[t]]
        y = table[j]+(table[j+1]-table[j])*((los-grid[j])/.125)[...,None]
        values[:,z] = (adj@y).reshape(4,-1)
    if tag=="fine_constant":
        np.testing.assert_allclose(values,ref.transpose(1,0,2),rtol=0,atol=1.e-8)
    data[tag] = values
write("profiles",profiles)
np.savez_compressed("prediction.npz",**data)

L = np.linalg.cholesky(C)
inv = np.linalg.inv(L)
base = read("baseline")
noise,sign = [],[]
seeds = range(912001,912017)
for seed in seeds:
    rng = np.random.default_rng(seed)
    noise.append((rng.normal(size=(2048,21))@L.T)[ids[test]])
    sign.append(rng.choice([-1.,1.],(2048,1))[ids[test]])
noise,sign = np.stack(noise),np.stack(sign)
trials,summary = [],[]
for source,signal in data.items():
    y = (signal[[0,3]][:,test,:][:,None,:,:]*sign+noise)@inv.T
    for fit,model in data.items():
        if source!=fit and {source,fit}!={"fine_constant","fine_grid"}:
            continue
        logQ,n,i,e = [predict(lib,y) for lib in model[:,train,:]@inv.T]
        for w in (0.,.25):
            alt = np.logaddexp(n+np.log(.5),i+np.log(.5-w))
            if w>0:
                alt = np.logaddexp(alt,e+np.log(w))
            diff = logQ-alt
            power,false = (diff>=np.log(10.)).mean(axis=2)
            common = dict(injection=source,fit=fit,weight=w)
            for k,seed in enumerate(seeds):
                if source==fit=="fine_constant":
                    row, = [r for r in base if r["pc"]=="100" and r["selection"]=="all" and
                            r["feature"]=="lines" and int(r["seed"])==seed and r["sigma"]=="0" and
                            float(r["weight"])==w]
                    np.testing.assert_allclose([power[k],false[k]],[float(row["power"]),float(row["false_Q"])])
                trials.append(dict(**common,seed=seed,power=power[k],false_Q=false[k]))
            summary.append(dict(**common,power=power.mean(),false_Q=false.mean(),min_false=false.min(),
                                max_false=false.max(),mean_log_odds=diff[1].mean()))
write("rates",summary)
write("trials",trials)
print("STELLAR_LIGHT_VERIFIED")
