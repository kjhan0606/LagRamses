"""Initial gas alignment at the frozen reciprocal peaks and random locations."""
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfftn,irfftn
from scipy.io import FortranFile
from g434_matched_density import grafic_density
from g434_initial_velocity import velocity

N=256
sites=dict(np.load('sites.npz',allow_pickle=False))
assert {k:len(v) for k,v in sites.items()}==dict(q=54,l=13610,random=8192)
centres=np.vstack(list(sites.values()))
assert centres.shape[1]==3 and np.all((centres>=0)&(centres<N))

def gas(folder):
    d,meta=grafic_density(folder/'ic_deltab')
    with FortranFile(folder/'ic_deltab','r') as src:
        reg=src.read_record(np.uint8)[12:32].view('<f4')
    np.testing.assert_allclose(meta['cell_mpc']*N*meta['h0']/100,100,rtol=2e-6)
    v=[velocity(folder/('ic_velb'+axis),reg,meta) for axis in 'xyz']
    return np.stack([d,*v]).reshape(4,-1),meta

def centred(x):
    return x-x.mean(axis=-1,keepdims=True)

def stats(x,y):
    # Last two axes are component and site within the local sphere.
    x,y=centred(x),centred(y)
    def inner(a,b):
        return np.einsum('...ij,...ij->...',a,b)/a.shape[-1]
    sx=np.sqrt(inner(x,x))
    sy=np.sqrt(inner(y,y))
    assert np.all(sx>0) and np.all(sy>0)
    r=inner(x,y)/(sx*sy)
    assert np.all(np.abs(r)<=1+1e-12)
    return np.stack((r,sx,sy),axis=-1)

def measure(q,l,radius):
    grid=np.arange(-radius,radius+1)
    offsets=np.stack(np.meshgrid(grid,grid,grid,indexing='ij'),axis=-1)
    offsets=offsets[(offsets**2).sum(-1)<=radius**2]
    assert len(offsets)=={4:257,8:2109}[radius]
    chunks=[]
    for i in range(0,len(centres),128):
        index=np.ravel_multi_index(((centres[i:i+128,None,:]+offsets)%N).transpose(2,0,1),(N,)*3)
        a,b=[v[:,index].transpose(1,0,2) for v in (q,l)]
        chunks.append(np.stack([stats(a[:,:1],b[:,:1]),stats(a[:,1:],b[:,1:])],axis=1))
    return np.concatenate(chunks)

def describe(x):
    return dict(count=len(x),negative=int(sum(x[:,0]<0)),r_p16_50_84=np.percentile(x[:,0],[16,50,84]).tolist(),
                median_q_scatter=float(np.median(x[:,1])),median_l_scatter=float(np.median(x[:,2])))

q,mq=gas(Path('music/q/ics/level_008'))
l,ml=gas(Path('music/l/ics/level_008'))
for k in ('aexp','origin_mpc','cell_mpc','h0','omega_b'):
    np.testing.assert_equal(mq[k],ml[k])
assert mq['omega_m']==mq['omega_b']<ml['omega_m']
assert np.isfinite(q).all() and np.isfinite(l).all()
np.testing.assert_allclose(stats(q[1:,:300],2-3*q[1:,:300])[0],-1,atol=1e-13)
freq=np.rint(N*np.fft.fftfreq(N)).astype(int)
remove=freq[:,None,None]**2+freq[None,:,None]**2+np.arange(N//2+1)**2<16
summary={}
arrays={}
for band in ('all','no_long'):
    if band=='no_long':
        for fields in (q,l):
            for field in fields:
                ft=rfftn(field.reshape((N,)*3))
                ft[remove]=0
                field[:]=irfftn(ft).ravel()
    report=summary[band]={}
    report['box_r']=[float(stats(q[s],l[s])[0]) for s in (slice(0,1),slice(1,4))]
    for radius in (4,8):
        arr=measure(q,l,radius)
        arrays[band+str(radius)]=arr
        start=0
        for group,xyz in sites.items():
            subset=arr[start:start+len(xyz)]
            report.setdefault(radius,{})[group]={label:describe(subset[:,j]) for j,label in enumerate(('density','velocity'))}
            start+=len(xyz)
        assert start==len(arr)
np.savez_compressed('alignment.npz',centres=centres,**arrays)
print(json.dumps(summary,indent=2,allow_nan=False))
