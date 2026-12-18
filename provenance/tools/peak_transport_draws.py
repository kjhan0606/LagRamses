"""Compare filtering the flux with removing long waves before forming the flux."""
import json
from pathlib import Path
import numpy as np
from scipy.fft import rfftn,irfftn,set_workers
from scipy.ndimage import maximum_filter,gaussian_filter
from qumond_parent_spectra import spline
from ramses_snapshot_units import M_PER_KPC

N=256
B=100.
f=2*np.pi/B
meta=json.loads(Path("music/normalization.json").read_text())
assert meta["redshift"]==99 and meta["h"]==.6736
conv=365.25*86400*1e6/(.01*(B/N/meta["h"])*M_PER_KPC)
cases=json.loads(Path("selection.json").read_text())["cases"]
assert [x["seed"] for x in cases]==list(range(8))
freq=np.rint(np.fft.fftfreq(N)*N).astype(int)
axes=(freq[:,None,None],freq[None,:,None],np.arange(129)[None,None,:])
s=sum(x*x for x in axes)
valid=(s>0)&(abs(axes[0])<128)&(abs(axes[1])<128)&(axes[2]<128)
window=((s>=16)&(s<=112**2))*np.exp(-.5*(2*np.pi/N)**2*s)
k=f*np.sqrt(np.arange(1,s.max()+1))
amp=np.sqrt(meta["force_pnorm"]*f**3*k**meta["nspec"])
tf={}
for name,key in [('q','velocity_factor_km_s_per_Mpc_h'),('l','lcdm_velocity_factor')]:
    table=np.loadtxt("music/"+name+"/transfer_z99.dat")
    tf[name]=[amp*spline(table,2,k),amp*spline(table,11,k)*meta[key]/k**2]
    if name=='l':
        displacement=amp*spline(table,1,k)/k**2

def matter(w,gas):
    # Reconstruct displaced CDM particles before applying the original CIC window.
    psi=1j*f*w*displacement[s-1]
    shifts=[N*(irfftn(psi*v).astype('f4').astype(float)/B).astype('f4').astype(float) for v in axes]
    dm=np.zeros_like(gas)
    y,z=np.indices((N,N))
    for i in range(N):
        x=np.column_stack([a[i].ravel() for a in shifts])
        x[:,0]+=i
        x[:,1]+=y.ravel()
        x[:,2]+=z.ravel()
        lo=np.floor(x).astype(int)
        r=x-lo
        for corner in np.ndindex(2,2,2):
            np.add.at(dm,tuple(((lo+corner)%N).T),np.prod(np.where(corner,r,1-r),axis=1))
    np.testing.assert_allclose(dm.mean(),1.,atol=1e-12,rtol=0)
    fb=meta['omega_b']/.315
    return gas*fb+(dm-1)*(1-fb)

def locations(x):
    d=irfftn(rfftn(x)*window)
    return np.argwhere((d>=2*d.std())&(d==maximum_filter(d,3,mode="wrap")))

def rates(w,model,idx):
    a,b=tf[model]
    def evaluate(u):
        d=irfftn(u*a[s-1])
        assert d.min()>-1
        psi=1j*f*u*b[s-1]
        out=np.zeros_like(d)
        for i,v in enumerate(axes):
            flux=(1+d)*irfftn(v*psi)
            out+=(np.roll(flux,1,i)-np.roll(flux,-1,i))*(conv/2)
        assert abs(out.mean())<1e-12*out.std()
        return gaussian_filter(out,1.,mode='wrap')
    full=evaluate(w)
    after=full-irfftn(rfftn(full)*(s<16))
    before=evaluate(w*(s>=16))
    return np.stack([v[idx] for v in (full,after,before)])

def stats(x):
    q,l=x
    out=dict(n=q.shape[1])
    for i,key in enumerate(('full','after','before')):
        out[key]=dict(q_in=int(sum(q[i]>0)),l_in=int(sum(l[i]>0)),both_in=int(sum((q[i]>0)&(l[i]>0))),
            opposite=int(sum(q[i]*l[i]<0)))
    for name,y in zip('ql',x):
        out[name]=dict(before_vs_full=int(sum(y[0]*y[2]<0)),after_vs_before=int(sum(y[1]*y[2]<0)))
    return out

ref=np.load("rates.npz",allow_pickle=False)
registered=np.load("sites.npz",allow_pickle=False)
def measure(case):
    seed=case['seed']
    w=N**1.5*rfftn(np.random.default_rng([20261218,293,seed]).standard_normal((N,)*3))
    w[~valid]=0.
    sites=dict(q=locations(irfftn(w*tf['q'][0][s-1])),l=locations(matter(w,irfftn(w*tf['l'][0][s-1]))))
    np.testing.assert_array_equal(sites['q'],case['sites'])
    sites['random']=np.column_stack(np.unravel_index(np.random.default_rng([20261218,778,seed]).choice(N**3,8192,replace=False),(N,)*3))
    if seed==0:
        sites['random']=registered['random']
    idx=tuple(np.vstack(list(sites.values())).T)
    x=np.stack([rates(w,m,idx) for m in 'ql'])
    assert np.isfinite(x).all() and not (x==0).any()
    result=dict(seed=seed)
    start=0
    for group,c in sites.items():
        sample=x[:,:,start:start+len(c)]
        start+=len(c)
        row=result[group]=stats(sample)
        if seed==0:
            _,left,right=np.intersect1d(np.ravel_multi_index(c.T,(N,)*3),
                np.ravel_multi_index(registered[group].T,(N,)*3),return_indices=True)
            row["same_sites"]=len(left)
            assert len(left)>.98*len(c) and len(left)>.98*len(registered[group])
            actual=np.array([[ref[f'{group}_{b}_{m}_rate'][right] for b in ('full','no_long')] for m in 'ql'])
            approx=sample[:,:2,left]
            rel=np.linalg.norm(approx-actual,axis=2)/np.linalg.norm(actual,axis=2)
            row['relative_l2']=rel.tolist()
            row['sign_errors']=np.sum(actual*approx<0,axis=2).tolist()
            assert rel.max()<.02
    return result
with set_workers(4):
    rows=[]
    for case in cases:
        rows.append(measure(case))
        print(json.dumps(rows[-1]),flush=True)
    out={}
    for group in ('q','l','random'):
        groups=[r[group] for r in rows]
        total=out[group]={'n':sum(g['n'] for g in groups)}
        for metric in ('full','before','after','q','l'):
            total[metric]={k:sum(g[metric][k] for g in groups) for k in groups[0][metric]}
        for model in ('q','l'):
            v=[g[model]['before_vs_full']/g['n'] for g in groups]
            total[model]['range']=[min(v),max(v)]
    Path('summary.json').write_text(json.dumps(dict(pooled=out,draws=rows),indent=2,allow_nan=False)+'\n')
