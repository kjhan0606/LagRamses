"""Velocity coherence at the registered short-mode peaks across eight draws."""
from pathlib import Path
import json
import numpy as np
from scipy.fft import rfftn,irfftn
from qumond_parent_spectra import spline

N=256
meta=json.loads(Path('music/normalization.json').read_text())
cases=json.loads(Path('selection.json').read_text())['cases']
assert [r['seed'] for r in cases]==list(range(8))
k0=2*np.pi/100
freq=np.rint(np.fft.fftfreq(N)*N).astype(int)
axes=[freq[:,None,None],freq[None,:,None],np.arange(129)[None,None,:]]
s=sum(f*f for f in axes)
valid=(s>0)&(abs(axes[0])<128)&(abs(axes[1])<128)&(axes[2]<128)
k=k0*np.sqrt(np.arange(1,s.max()+1))
amplitudes=[]
for branch,key in [('q','velocity_factor_km_s_per_Mpc_h'),('l','lcdm_velocity_factor')]:
    tf=spline(np.loadtxt('music/'+branch+'/transfer_z99.dat'),11,k)
    amplitudes.append(np.sqrt(meta['force_pnorm']*k0**3*k**meta['nspec'])*tf*meta[key]/k**2)

def dot(a,b):
    return np.einsum('ijk,ijk->j',a,b)/a.shape[-1]

def regions(sites,r):
    a=np.arange(-r,r+1)
    dx=np.stack(np.meshgrid(a,a,a,indexing='ij'),axis=-1)
    dx=dx[(dx**2).sum(-1)<=r*r]
    return np.ravel_multi_index(((sites[:,None,:]+dx)%N).transpose(2,0,1),(N,)*3)

reference=np.load('alignment.npz')
rows=[]
for case in cases:
    seed=case['seed']
    sites=np.array(case['sites'])
    if not seed:
        np.testing.assert_array_equal(sites,reference['centres'][:len(sites)])
    controls=np.column_stack(np.unravel_index(np.random.default_rng([20261218,778,seed]).choice(N**3,512,replace=False),(N,)*3))
    centres=np.vstack((sites,controls))
    idx={r:regions(centres,r) for r in (4,8)}
    white=np.random.default_rng([20261218,293,seed]).standard_normal((N,)*3)
    w=rfftn(white)/N**1.5
    w[~valid]=0
    for band in ('all','no_long'):
        if band=='no_long':
            w[s<16]=0
        fields=[]
        for amp in amplitudes:
            psi=1j*N**3*k0*w*amp[s-1]
            fields.append({r:[] for r in idx})
            for axis in axes:
                field=irfftn(axis*psi).ravel()
                for r in idx:
                    values=field[idx[r]]
                    fields[-1][r].append(values-values.mean(axis=1,keepdims=True))
        for r in idx:
            a,b=[np.stack(f[r]) for f in fields]
            sig=np.sqrt(dot(a,a)*dot(b,b))
            assert np.all(sig>0)
            corr=dot(a,b)/sig
            assert np.max(abs(corr))<=1+1e-12
            row=dict(seed=seed,band=band,radius=r)
            if seed==0:
                diff=corr[:len(sites)]-reference[band+str(r)][:len(sites),1,0]
                row['max_abs_difference_from_music']=float(np.max(abs(diff)))
            for key,v in [('peaks',corr[:len(sites)]),('controls',corr[len(sites):])]:
                row[key]=dict(n=len(v),negative=int(sum(v<0)),median=float(np.median(v)))
            rows.append(row)
    print('done',seed,flush=True)
out=[]
for r in (4,8):
    for group in ('peaks','controls'):
        v={b:np.array([x[group]['median'] for x in rows if x['band']==b and x['radius']==r]) for b in ('all','no_long')}
        delta=v['no_long']-v['all']
        out.append(dict(radius=r,group=group,median_all=np.median(v['all']),median_no_long=np.median(v['no_long']),
                        negative_all=int(sum(v['all']<0)),negative_no_long=int(sum(v['no_long']<0)),
                        decreased=int(sum(delta<0)),min_change=delta.min(),max_change=delta.max()))
Path('summary.json').write_text(json.dumps(dict(summary=out,draws=rows),indent=2,allow_nan=False)+'\n')
