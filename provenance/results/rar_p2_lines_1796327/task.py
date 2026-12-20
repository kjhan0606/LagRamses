"""Paired spectral response along the chord joining two streaming fields."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import toeplitz
from scipy.special import ndtr

sys.path.insert(0, ".")
from radial import setup, ins
from fixed import ARCSEC, KPC, nfw, read, write

N = 512


def templates(dv, half):
    n = round(half/dv)
    v = np.arange(-n,n+1)*dv
    np.testing.assert_allclose(v[-1],half)
    edges = (np.arange(-n-1,n+3)-.5)*dv
    centers = np.arange(15.,116.,20.)
    odd = np.exp(-.5*((v[:,None]-centers)/15.)**2)
    basis = np.column_stack((v,odd-odd[::-1]))
    np.testing.assert_allclose(basis,-basis[::-1],atol=1.e-12)
    grid = np.arange(-400.,400.01,.125)
    tables = {}
    for s in ins.SIGMAS:
        p = np.diff(ndtr((edges[None,:]-grid[:,None])/s),axis=1)
        t = (.25*p[:,2:]+.5*p[:,1:-1]+.25*p[:,:-2])@basis
        np.testing.assert_allclose(t,-t[::-1],atol=1.e-10)
        tables[s]=t
    return basis,grid,tables


def residual(vectors, cov, offset):
    # Axis order is pair, annulus, spectral weight, signal or template.
    y = vectors[:,offset:].reshape(len(vectors),-1,4)
    L = np.linalg.cholesky(cov[offset*vectors.shape[2]:,offset*vectors.shape[2]:])
    z = np.linalg.inv(L)@y
    Q,R = np.linalg.qr(z[:,:,1:])
    assert np.min(abs(np.diagonal(R,axis1=1,axis2=2)))>1.e-10
    x = z[:,:,0]
    full = np.linalg.norm(x,axis=1)
    norms = [full]
    for j in range(3):
        x = x-Q[:,:,j]*np.sum(Q[:,:,j]*x,axis=1,keepdims=True)
        norms.append(np.linalg.norm(x,axis=1))
    return np.array(norms)


def main():
    forces = np.load("force.npz",allow_pickle=False)
    stored = np.load("signals.npz",allow_pickle=False)
    x = np.r_[0.,forces["radius"]]
    rows, checks, sample = [],[],{}
    ids = np.random.default_rng(20261227).permutation(4096)
    first_order = None
    for row in read("selection"):
        i, name, tag, prior = int(row["index"]),row["name"],row["batch"],row["prior"]
        key = f"{i}_{prior}"
        if first_order!=i:
            entry, = [u for u in read("rings") if u["name"]==name]
            field,data,design,radial,view,rms,dv = setup(entry,float(row["strength"]))
            np.testing.assert_allclose(design,stored[f"design{i}"],atol=1.e-10)
            widths = {float(t["half_width"]) for t in read("contributions")
                      if t["name"]==name and t["policy"]=="cover"}
            half, = widths
            basis,grid,tables = templates(dv,half)
            n = len(design)
            first_order = i
        print(key,name,flush=True)
        source = np.load(tag+"-draws.npz",allow_pickle=False)
        order = json.loads(Path(tag+"-contract.json").read_text())["candidate_order"]
        prefix = f"candidate{order.index(name)}_{prior}_"
        good = np.maximum(stored[key+"_base_bad"],stored[key+"_fine_bad"]).max(axis=0)==0.
        test = ids[good[ids]][:N]
        assert len(test)==N and stored[key+"_fine_limit"][:,test].max()<=half
        sample[key+"_indices"] = test
        d,h,c = [source[prefix+k][test] for k in ("distance_mpc","halo_mass_msun","concentration")]
        rng = np.random.default_rng(20261220)
        sigma = rng.choice(ins.SIGMAS,4096)[test]
        delta = rng.normal(0.,5.,4096)[test]
        b,q = [np.interp(radial,x,np.r_[0.,a])*KPC/1.e6 for a in forces[key+"_fine"]]
        vectors = np.zeros((N,n,7,4))
        maximum = 0.
        direct_error = 0.
        for t in range(N):
            r = d[t]*field["radius"]*1.e3/ARCSEC
            pressure = sigma[t]**2*field["slope"]
            speed2 = np.stack((r*q,r*b+nfw(h[t:t+1],c[t:t+1],r[None])[0]))+pressure
            assert speed2.min()>=0
            v = np.sqrt(speed2)*view+delta[t]
            j = np.floor((v-grid[0])/.125).astype(int)
            assert j.min()>=0 and j.max()+1<len(grid)
            table = tables[sigma[t]]
            y = table[j]+(table[j+1]-table[j])*((v-grid[j])/.125)[:,:,None]
            maximum = max(maximum,abs(y[:,:,0]-v).max())
            # Use the full first moment in the first component, as in 1796188.
            y[:,:,0] = v
            diff = y[0]-y[1]
            gap = v[0]-v[1]
            slope = np.divide(diff,gap[:,None],out=np.zeros_like(diff),where=abs(gap[:,None])>1.e-8)
            same = abs(gap)<=1.e-8
            if same.any():
                a = j[0,same]
                slope[same] = (table[a+1]-table[a])/.125
            slope[:,0] = 1.
            np.testing.assert_allclose(slope*gap[:,None],diff,atol=1.e-9)
            vectors[t,:,:,0] = field["adjoint"]@diff
            for k in range(3):
                vectors[t,:,:,k+1] = field["adjoint"]@(slope*(view*radial**k)[:,None])
            if t==0:
                for k in range(7):
                    check = (field["weights"]*field["convolve_emission"](diff[:,k])).sum(axis=(1,2))
                    direct_error = max(direct_error,abs(check-vectors[t,:,k,0]).max())
        assert maximum<1.e-4 and direct_error<1.e-9
        ref = stored[key+"_fine"]
        np.testing.assert_allclose(vectors[:,:,0,0],ref[0,test]-ref[1,test],atol=1.e-9)
        np.testing.assert_allclose(vectors[:,:,0,1:3],np.broadcast_to(design,(N,n,2)),atol=1.e-10)
        checks.append(dict(name=name,prior=prior,n=N,half_width=half,max_edge_error=maximum,
                           max_projection_error=direct_error))
        for mode in ins.NOISE_MODELS:
            velocity = basis[:,0]
            k = np.zeros(len(velocity))
            k[0] = 1.
            if mode==ins.NOISE_MODELS[1]:
                k[1:3] = [2/3,1/6]
            F = basis.T@toeplitz(k)@basis
            cov = ins.noise_covariance(data,field,rms,velocity,mode)
            joint = np.kron(cov/F[0,0],F)
            np.testing.assert_allclose(joint[::7,::7],cov)
            first = residual(vectors[:,:,:1],cov,0)
            for offset in (0,1):
                combined = residual(vectors,joint,offset)
                if offset==0:
                    assert np.all(first<=combined+1.e-7)
                sample[f"{key}_{mode}_{offset}"] = combined
                cases = [("spectral",combined)]
                if offset==0:
                    cases.append(("first",first))
                    sample[f"{key}_{mode}_first"]=first
                for method, scores in cases:
                    for label, distance in zip(("full","constant","affine","quadratic"),scores,strict=True):
                        rows.append(dict(name=name,prior=prior,noise=mode,offset=offset,method=method,
                                    removed=label,median=np.median(distance),mean_d2=np.mean(distance**2),
                                    accuracy=ndtr(.5*distance).mean()))
    write("comparison",rows)
    write("checks",checks)
    np.savez_compressed("sample.npz",**sample)
    print("LINE_SHAPE_CHECKED")


if __name__=="__main__":
    main()
