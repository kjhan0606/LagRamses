"""Replace the integrated intensity after beam convolution, preserving local line shapes."""
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,".")
from bank import N, counterfactual, templates, ins
from fixed import ARCSEC, KPC, nfw, read, write

ops = np.load("operator.npz",allow_pickle=False)
forces = np.load("force.npz",allow_pickle=False)
bank = np.load("bank.npz",allow_pickle=False)
x = np.r_[0.,forces["radius"]]
rng = np.random.default_rng(20261220)
sigmas = rng.choice(ins.SIGMAS,4096)
offsets = rng.normal(0.,5.,4096)
checks,out = [],{}
for row in read("selection"):
    i,name,tag,prior = int(row["index"]),row["name"],row["batch"],row["prior"]
    key = f"{i}_{prior}"
    print(name,key,flush=True)
    radial,radius,view,intensity,slope,ref,adj,dv = [
        ops[f"{k}{i}"] for k in ("radial","radius","view","intensity","slope","ref","adj","dv")]
    half, = {float(t["half_width"]) for t in read("contributions")
             if t["name"]==name and t["policy"]=="cover"}
    _,grid,tables = templates(float(dv),half)
    source = np.load(tag+"-draws.npz",allow_pickle=False)
    order = json.loads(Path(tag+"-contract.json").read_text())["candidate_order"]
    prefix = f"candidate{order.index(name)}_{prior}_"
    test = bank[key+"_indices"]
    assert len(np.unique(test))==2*N
    d,h,c = [source[prefix+k][test] for k in ("distance_mpc","halo_mass_msun","concentration")]
    b,q = [np.interp(radial,x,np.r_[0.,a])*KPC/1.e6 for a in forces[key+"_fine"]]
    signals = np.zeros((2,2,2*N,len(ref),7))
    rep = bank[key][:2]
    error = 0.
    for t,idx in enumerate(test):
        r = d[t]*radius*1.e3/ARCSEC
        s = sigmas[idx]
        speed2 = np.stack((r*q,r*b+nfw(h[t:t+1],c[t:t+1],r[None])[0]))+s**2*slope
        assert speed2.min()>0.
        pairs = counterfactual(np.sqrt(speed2),intensity,radial)[:2]
        v = pairs*view+offsets[idx]
        j = np.floor((v-grid[0])/.125).astype(int)
        assert j.min()>=0 and j.max()+1<len(grid)
        table = tables[s]
        y = table[j]+(table[j+1]-table[j])*((v-grid[j])/.125)[...,None]
        signals[:,:,t] = adj@y
        error = max(error,np.max(abs(ref@y-rep[:,:,t])))
    assert error<1.e-8 and np.isfinite(signals).all()
    gain = (adj@view)/(ref@view)
    scaled = rep*gain[:,None]
    C = bank[f"{i}_autocorrelation_hanning"]
    inv = np.linalg.inv(np.linalg.cholesky(C))
    for label,base in (("original",rep),("gain",scaled)):
        norm = np.linalg.norm((signals-base).reshape(2,2,2*N,-1)@inv.T,axis=-1)
        for m in range(2):
            z = norm[0,m]
            checks.append(dict(index=i,name=name,prior=prior,reference=label,model=["Q","NFW"][m],
                          original_error=error,median=np.median(z),p95=np.quantile(z,.95)))
    out[key] = signals
    out[f"gain{i}"] = gain
assert len(checks)==56
write("checks",checks)
np.savez_compressed("screened.npz",**out)
print("SCREEN_VERIFIED")
