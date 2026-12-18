"""Truncate the adjoint QUMOND projection at the fixed initial peaks."""
import json
from pathlib import Path
import numpy as np
from scipy.fft import rfftn,irfftn,set_workers
from peak_long_response import draw,N,C,H,F,solve

prior=np.load("forces.npz",allow_pickle=False)
radii=(2,4,8,16)
def flux(g):
    norm=np.sqrt(np.sum(g*g,axis=0))
    return g*(.5+np.sqrt(.25+np.divide(1.,norm,out=np.zeros_like(norm),where=norm>0)))

def measure(seed,n,ids,taper=False):
    step=n//N
    sites=prior[f"sites_{seed}"][ids]*step
    def saved(name):
        return prior[f"fine_{name}" if step==2 else f"{name}_seed{seed}"][ids]
    coord,j,baryon,_=draw(seed)
    def gravity(mask):
        src=1j*C*baryon*mask/(H*F*j)
        half=np.zeros((n,n,n//2+1),complex)
        g=np.empty((3,n,n,n))
        for i,c in enumerate(coord):
            half[coord]=n**3*c*src
            g[i]=irfftn(half)
        return g
    short=gravity(j>=256)
    long=gravity(j<256)
    ext=long[(slice(None),*sites.T)]
    np.testing.assert_allclose(np.linalg.norm(ext,axis=0),saved("external_1600"),rtol=1e-11)
    f=2*np.pi*np.fft.fftfreq(n)
    axes=f[:,None,None],f[None,:,None],f[None,None,:n//2+1]
    k2=sum(a**2 for a in axes)
    k2[0,0,0]=np.inf
    k2[n//2,:,:]=k2[:,n//2,:]=k2[:,:,n//2]=np.inf
    # The longitudinal projector is self-adjoint. Apply it to the
    # three-axis difference stencil once, before restricting its support.
    weight=sum(1j*a*np.sin(step*a)/3 for a in axes)/k2
    adj=np.stack([irfftn(a*weight) for a in axes])
    del weight
    result=dict(ids=ids,exact=saved("q_increment_1600"),background=saved("q_long_1600"),
                isolated=saved("q_short"),external=saved("external_1600"))
    np.testing.assert_allclose(result["exact"]+result["background"],saved("q_total_1600"),atol=1e-14)
    # Independent full periodic projection for one uniform field per draw.
    full=solve(short,ext[:,0],axes,k2)
    x=sites[0]
    result["uniform_full"]=np.array(sum(v[tuple((x-d)%n)]-v[tuple((x+d)%n)]
                for v,d in zip(full,step*np.eye(3,dtype=int)))/6)
    del full,k2
    # Check the translated adjoint against direct FFT solves on the first
    # selected site. Work in slabs so the fine grid fits in memory.
    exact=uniform=0.
    for i in range(0,n,8):
        idx=np.ix_(*[(np.arange(i,i+8)-x[0])%n,(np.arange(n)-x[1])%n,(np.arange(n)-x[2])%n])
        k=adj[(slice(None),*idx)]
        a,b=short[:,i:i+8],long[:,i:i+8]
        e=ext[:,0,None,None,None]
        exact+=np.sum(k*(flux(a+b)-flux(b)))
        uniform+=np.sum(k*(flux(a+e)-flux(e)))
    np.testing.assert_allclose([exact,uniform],[result['exact'][0],result['uniform_full']],atol=1e-12,rtol=1e-10)
    for radius in radii:
        r=radius*step
        u=np.arange(-r,r+1)
        offsets=np.stack(np.meshgrid(u,u,u,indexing="ij"),axis=-1)
        offsets=offsets[(offsets**2).sum(-1)<=r*r]
        k=adj[(slice(None),*offsets.T)]
        np.testing.assert_allclose(k.sum(axis=1),0.,atol=1e-12)
        if taper:
            # Unity in the inner half, cosine to zero in the outer half.
            t=np.clip(2*np.linalg.norm(offsets,axis=1)/r-1,0,1)
            k=k*(.5+.5*np.cos(np.pi*t))
            np.testing.assert_allclose(k.sum(axis=1),0.,atol=1e-12)
        gradient=[]
        variable=[]
        frozen=[]
        for center,e in zip(sites,ext.T):
            idx=(slice(None),*((offsets+center)%n).T)
            a,b=short[idx],long[idx]
            variable.append(np.sum(k*(flux(a+b)-flux(b))))
            frozen.append(np.sum(k*(flux(a+e[:,None])-flux(e[:,None]))))
            if taper:
                dx=np.eye(3,dtype=int)
                def sample(shift):
                    return long[(slice(None),*((center+shift*dx)%n).T)]
                jac=(sample(1)-sample(-1))/2
                linear=e[:,None]+jac@offsets.T
                gradient.append(np.sum(k*(flux(a+linear)-flux(linear))))
        if taper:
            result[f'gradient_{radius}']=np.array(gradient)
        result[f'variable_{radius}']=np.array(variable)
        result[f'uniform_{radius}']=np.array(frozen)
    return result

def summary(a):
    target=a["exact"]
    def metric(pred):
        return dict(relative_l2=float(np.linalg.norm(pred-target)/np.linalg.norm(target)),
                    abs_error_p90_over_rms=float(np.percentile(abs(pred-target),90)/np.sqrt(np.mean(target**2))),
                    total_sign_errors=int(sum((pred+a["background"])*(target+a["background"])<0)))
    return dict(count=len(target),outward=int(sum(target+a["background"]<0)),
                isolated=metric(a["isolated"]),**{f"{label}_{r}":metric(a[f"{label}_{r}"])
                       for label in ("uniform","variable","gradient") for r in radii if f"{label}_{r}" in a})

def main(taper=False):
    draws=[]
    for seed in range(8):
        ids=np.random.default_rng([20261218,176,seed]).choice(len(prior[f"sites_{seed}"]),128,replace=False)
        draws.append(measure(seed,256,ids,taper))
        print("verified",seed,flush=True)
        if seed==0:
            fine=measure(seed,512,ids,taper)
            print("verified fine",flush=True)
    pooled={k:np.hstack([d[k] for d in draws]) for k in draws[0]}
    assert all(np.isfinite(v).all() for v in pooled.values())
    if taper:
        with np.load("sharp.npz",allow_pickle=False) as sharp:
            for prefix,data in (("",pooled),("fine_",fine)):
                for key in ("exact","background","external","ids","uniform_full"):
                    np.testing.assert_allclose(data[key],sharp[prefix+key],rtol=1e-12,atol=1e-15)
    np.savez_compressed("local.npz",**pooled,**{"fine_"+k:v for k,v in fine.items()})
    Path("summary.json").write_text(json.dumps(dict(pooled=summary(pooled),fine=summary(fine),
        cases=[summary(d) for d in draws]),indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    with set_workers(4):
        import sys
        main(taper=sys.argv[1:]==["--taper"])
