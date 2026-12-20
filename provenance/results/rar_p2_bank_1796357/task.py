"""Build disjoint libraries for forward modelling of blind spectral injections."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import toeplitz

sys.path.insert(0, ".")
from lines import templates
from radial import setup, ins
from fixed import ARCSEC, KPC, nfw, read, write

N = 1024


def split(good, i):
    # Split raw indices before any rejection and use the same partition
    # across stellar priors. Shuffle separately in each independent field.
    halves = np.random.default_rng(386501).permutation(4096).reshape(2,-1)
    rng = np.random.default_rng(386502+i)
    a,b = [rng.permutation(t[good[t]])[:N] for t in halves]
    assert len(a)==len(b)==N and not np.intersect1d(a,b).size
    return np.r_[a,b]


def counterfactual(speed, intensity, radial):
    # At fixed geometric mean, preserve either the quadratic log ratio
    # or the remaining log ratio. Both controls have positive speed.
    assert speed.min()>0
    mean = np.sqrt(speed[0]*speed[1])
    contrast = np.log(speed[0]/speed[1])
    R = np.column_stack([np.ones_like(radial),radial,radial**2])
    W = intensity*mean**2
    W /= W.sum()
    coeff = np.linalg.solve(R.T@(W[:,None]*R),R.T@(W*contrast))
    smooth = R@coeff
    resid = contrast-smooth
    assert np.max(abs(R.T@(W*resid)))<1.e-9
    pairs = np.stack([mean*np.exp(np.array([.5,-.5])[:,None]*u)
                      for u in (contrast,smooth,resid)])
    assert np.max(abs(pairs[0]-speed))<1.e-8
    assert np.max(abs(pairs[1]*pairs[2]/mean-speed))<1.e-8
    return pairs


def main():
    forces = np.load("force.npz",allow_pickle=False)
    stored = np.load("signals.npz",allow_pickle=False)
    x = np.r_[0.,forces["radius"]]
    checks,bank = [],{}
    rng = np.random.default_rng(20261220)
    sigmas = rng.choice(ins.SIGMAS,4096)
    offsets = rng.normal(0.,5.,4096)
    last = None
    for row in read("selection"):
        i,name,tag,prior = int(row["index"]),row["name"],row["batch"],row["prior"]
        key = f"{i}_{prior}"
        if last!=i:
            entry, = [u for u in read("rings") if u["name"]==name]
            field,data,design,radial,view,rms,dv = setup(entry,float(row["strength"]))
            w = [t for t in read("contributions") if t["name"]==name and t["policy"]=="cover"]
            half, = {float(t["half_width"]) for t in w}
            group, = {int(t["pgc"]) for t in w}
            basis,grid,tables = templates(dv,half)
            n = len(design)
            for mode in ins.NOISE_MODELS:
                k = np.zeros(len(basis))
                k[0] = 1.
                if mode==ins.NOISE_MODELS[1]:
                    k[1:3] = [2/3,1/6]
                F = basis.T@toeplitz(k)@basis
                cov = ins.noise_covariance(data,field,rms,basis[:,0],mode)
                C = np.kron(cov/F[0,0],F)
                np.linalg.cholesky(C)
                np.testing.assert_allclose(C[::7,::7],cov)
                bank[f"{i}_{mode}"] = C
            last = i
        print(key,name,flush=True)
        source = np.load(tag+"-draws.npz",allow_pickle=False)
        order = json.loads(Path(tag+"-contract.json").read_text())["candidate_order"]
        prefix = f"candidate{order.index(name)}_{prior}_"
        good = np.maximum(stored[key+"_base_bad"],stored[key+"_fine_bad"]).max(axis=0)==0.
        test = split(good,i)
        bank[key+"_indices"] = test
        d,h,c = [source[prefix+k][test] for k in ("distance_mpc","halo_mass_msun","concentration")]
        b,q = [np.interp(radial,x,np.r_[0.,a])*KPC/1.e6 for a in forces[key+"_fine"]]
        signals = np.zeros((3,2,2*N,n,7))
        truncated = np.zeros(3,int)
        peak = np.zeros(3)
        for t,idx in enumerate(test):
            r = d[t]*field["radius"]*1.e3/ARCSEC
            s = sigmas[idx]
            speed2 = np.stack((r*q,r*b+nfw(h[t:t+1],c[t:t+1],r[None])[0]))+s**2*field["slope"]
            assert speed2.min()>0.
            pairs = counterfactual(np.sqrt(speed2),field["intensity"],radial)
            v = pairs*view+offsets[idx]
            vmax = np.max(abs(v),axis=(1,2))
            peak = np.maximum(peak,vmax)
            truncated += vmax+6*s+2*dv>half
            j = np.floor((v-grid[0])/.125).astype(int)
            assert j.min()>=0 and j.max()+1<len(grid)
            table = tables[s]
            y = table[j]+(table[j+1]-table[j])*((v-grid[j])/.125)[...,None]
            signals[:,:,t] = field["adjoint"]@y
        assert truncated[0]==0 and np.isfinite(signals).all()
        error = abs(signals[0,:,:,:,0]-stored[key+"_fine"][:,test]).max()
        assert error<1.e-6
        bank[key] = signals
        checks.append(dict(index=i,name=name,pgc=group,prior=prior,nfit=N,ntest=N,
                          rings=n,half=half,first_error=error,max_full=peak[0],
                          max_smooth=peak[1],max_residual=peak[2],outside_smooth=truncated[1],
                          outside_residual=truncated[2]))
    assert len(checks)==14
    write("checks",checks)
    np.savez_compressed("bank.npz",**bank)
    print("BLIND_BANK_VERIFIED")


if __name__=="__main__":
    main()
