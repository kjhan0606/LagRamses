"""Compare G451 gas initial conditions to the signed transfers before any evolution."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.fft import fftn, irfft, next_fast_len, rfft
from scipy.interpolate import CubicSpline

from g451_matched_density import original, subtract_gradient
from lcdm_g434_trace_density import grid

N, B, S = 4096, 256, 16
DK = 2*np.pi/25.
PNORM, NS = 3.02318319258e-11, .965
X = np.arange(S)-(S-1)/2.


def transfer(m):
    if m == "extended":
        with np.load("samples.npz",allow_pickle=False) as f:
            assert f["redshift"].item() == 99.
            k = f["q_Mpc_inv"].astype(float)/.6736
            d = f["transfer"].astype(float)[:,0]
    else:
        raw = np.loadtxt(m+".dat")
        k, d = raw[:,0], raw[:,2]
        if m == "q":
            np.testing.assert_array_equal(d, raw[:,6])
    assert k[0] < DK and k[-1] >= DK*np.sqrt(3)*N/2 and (np.diff(k)>0).all()
    assert (d.min()>0) == (m=="l")
    spline = CubicSpline(np.log(k),np.log(d) if m=="l" else d,bc_type="natural",extrapolate=False)
    def amplitude(wave):
        v = spline(np.log(wave))
        return (np.exp(v) if m=="l" else v)*np.sqrt(PNORM*DK**3*wave**NS)
    return amplitude


def shell_weights(n):
    """Count modes and sum the power outside a constant or a plane on 16^3 points."""
    j = np.arange(1+n//2)
    times = np.full(len(j),2.)
    times[[0,-1]] = 1.
    e = np.exp(2j*np.pi/n*j[:,None]*X)
    c = abs(e.mean(axis=1))**2
    slope = abs(e@X)**2 / (S*(X@X))
    size = 3*(n//2)**2+1
    pad = next_fast_len(size)
    def spec(w):
        return rfft(np.bincount(j*j,weights=times*w),pad)
    def back(a):
        return irfft(a,pad)[:size].copy()
    raw = back(spec(1.)**3)
    count = np.rint(raw)
    assert np.max(abs(count-raw)) < 1.e-4 and count.min()==0 and count.sum()==n**3
    del raw
    a = spec(c)
    within = count-back(a**3)
    residual = within-3*back(spec(slope)*a**2)
    del a
    # Avoid cancelling nearly equal shell sums at the longest wavelengths.
    r = min(40,n//2)
    i,k,l = np.indices((r+1,)*3)
    s = (i*i+k*k+l*l).ravel()
    weight = (times[i]*times[k]*times[l]).ravel()
    mean = c[i]*c[k]*c[l]
    tilt = slope[i]*c[k]*c[l]+c[i]*slope[k]*c[l]+c[i]*c[k]*slope[l]
    stop = size if r == n//2 else r*r+1
    for old, new in ((count,1.),(within,1.-mean),(residual,1.-mean-tilt)):
        direct = np.bincount(s,weights=weight*np.ravel(new))[:stop]
        np.testing.assert_allclose(direct,old[:stop],rtol=1.e-10,atol=1.e-7)
        old[:stop] = direct
    assert min(residual.min(),(within-residual).min(),(count-within).min()) > -1.e-6
    np.testing.assert_allclose([within.sum(),residual.sum()],
                               n**3*(1.-np.array([1.,4.])/S**3),rtol=2.e-11)
    return count,within,residual


def ensemble(tf):
    count,within,residual = shell_weights(N)
    edge = np.array([1,2,4,8,16,32,64,128,256,512,1024,2048,4096])
    totals = {name:np.zeros((3,len(edge)-1)) for name in (*tf.keys(),"change")}
    for start in range(1,len(count),250000):
        ix = start+np.flatnonzero(count[start:start+250000])
        k = DK*np.sqrt(ix)
        band = np.searchsorted(edge[1:]**2,ix,side="right")
        amp = {m:f(k) for m,f in tf.items()}
        amp["change"] = amp["q"]-amp["extended"]
        for m,v in amp.items():
            for row,counts in zip(totals[m],(count,within,residual)):
                row += np.bincount(band,weights=counts[ix]*v**2,minlength=len(row))
    out = {}
    for m,arr in totals.items():
        assert (arr>=0).all() and np.isfinite(arr).all()
        out[m] = dict(rms=np.sqrt(arr.sum(axis=1)).tolist(),
                      variance_per_band=arr.tolist(),
                      fraction_n_ge_128=(arr[:,7:].sum(axis=1)/arr.sum(axis=1)).tolist())
    return dict(edges_n=edge.tolist(), minimum_k=DK, models=out)


def compare(x,y):
    # x is the independently predicted field, y the GRAFIC measurement.
    xx,yy = np.vdot(x,x).real, np.vdot(y,y).real
    xy = np.vdot(x,y).real
    return dict(predicted_rms=np.sqrt(xx/x.size), measured_rms=np.sqrt(yy/y.size),
                correlation=xy/np.sqrt(xx*yy), relative_distance=np.linalg.norm(x-y)/np.sqrt(yy))


def modes(seed):
    path = seed/"l/wnoise_0008.bin"
    np.testing.assert_array_equal(np.fromfile(path,dtype="<u4",count=3),[B]*3)
    noise = np.memmap(path,dtype="<f8",offset=12,mode="r",shape=(B,)*3)
    return fftn(noise,norm="ortho")


def synthesize(cube,j,xyz):
    """Evaluate the same low modes at the centres of the fine cells in each parent."""
    g = np.exp(2j*np.pi/B*X[:,None]*j/S)
    phase = np.exp(2j*np.pi/B*xyz[:,:,None]*j)
    out = np.empty((len(xyz),S,S,S))
    for start in range(0,len(xyz),100):
        sl = slice(start,start+100)
        bx,by,bz = (phase[sl,i,None,:]*g for i in range(3))
        f = np.einsum("ijk,nxi->nxjk",cube,bx,optimize=True)
        f = np.einsum("nxjk,nyj->nxyk",f,by,optimize=True)
        f = np.einsum("nxyk,nzk->nzyx",f,bz,optimize=True)
        assert abs(f.imag).max()<1e-12
        out[sl] = f.real
    return out


def realised(seed,tf):
    parent = np.genfromtxt("parent_cells.csv.gz",delimiter=",",names=True)
    prior = json.loads(Path("matched.json").read_text())
    xyz = np.column_stack([parent[k] for k in ("ix","iy","iz")]).astype(int)
    xyz = xyz[~np.isin(parent["parent_id"],prior["excluded"])]
    assert len(xyz)==prior["common_parents"]
    noise = modes(seed)
    out = {}
    for m in ("q","l"):
        data,offset = grid(seed/m/"ics/level_008/ic_deltab",99,8,omega_m=.315 if m=="l" else .0493017)
        np.testing.assert_array_equal(offset,0)
        saved = fftn(data.astype(float).T)/B**3
        actual = (original(seed,m,xyz)-1.).reshape(-1,S,S,S)
        def pieces(x):
            w = x-x.mean(axis=(1,2,3),keepdims=True)
            return (x-x.mean(),w,subtract_gradient(w))
        target = pieces(actual)
        stats = prior["common"]["initial"]["12"][m]
        for field,name in zip(target,("rms","within_parent_rms","after_gradient_rms")):
            np.testing.assert_allclose(np.sqrt(np.mean(field**2)),stats[name],rtol=1.e-7,atol=1.e-16)
        out[m] = {}
        for radius in (1,4,8):
            j = np.arange(-radius,radius+1)
            ix = np.ix_(j,j,j)
            n = np.sqrt(sum(d*d for d in ix))
            mask = (n>0)&(n<=radius)
            cube = np.zeros_like(n,dtype=complex)
            cube[mask] = noise[ix][mask]*tf[m](DK*n[mask])
            base = compare(cube[mask],saved[ix][mask])
            estimated = synthesize(cube,j,xyz)
            terms = [compare(x,y) for x,y in zip(pieces(estimated),target)]
            out[m][radius] = dict(base=base, predicted_mean=estimated.mean(),
                                  measured_mean=actual.mean(), region=terms)
            print(m,radius,base,terms[0],flush=True)
    return out


if __name__=="__main__":
    tf = {m:transfer(m) for m in ("l","q","extended")}
    shell_weights(64)
    results = dict(components=["density","within","after_gradient"],
                   realised=realised(Path(sys.argv[1]),tf),ensemble=ensemble(tf))
    Path("predictions.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
