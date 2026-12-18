"""Compare signed initial densities in a common window with matched Fourier coefficients."""
import csv
import json
import numpy as np
from pathlib import Path
from scipy.fft import rfftn,irfftn
from qumond_parent_spectra import spline

N=256
xyz=np.load('fields.npz',allow_pickle=False)['xyz']
assert xyz.shape==(15116,3)
# Unwrap the small region around the first point before recentering it.
d=(xyz-xyz[0]+128)%256-128
d-=np.rint(d.mean(axis=0)).astype(int)
assert np.max(abs(d))<64
coord=[np.unique(a,return_inverse=True) for a in d.T]
sub=tuple(j for _,j in coord)
meta=json.loads(Path('music/normalization.json').read_text())
tabs=[np.loadtxt(f'music/{b}/transfer_z99.dat') for b in 'ql']
freq=np.rint(np.fft.fftfreq(N)*N).astype(int)
def setup(side):
    f=2*np.pi/side
    cut=112*side//100
    k=f*np.sqrt(np.arange(1,cut**2+1))
    amp=np.sqrt(meta['force_pnorm']*f**3*k**meta['nspec'])
    return [np.r_[0.,amp*spline(t,2,k)] for t in tabs]
large,small=setup(100),setup(25)
idx=np.arange(-112,113)
pos=np.arange(113)
sq=idx[:,None,None]**2+idx[None,:,None]**2+pos**2
sq[sq>112**2]=0
ix=np.ix_(idx,idx,pos)
# A 25 Mpc/h periodic box takes every fourth wavevector. At shared k the
# normalized Gaussian deviates coincide. The Fourier volume factor is 4^1.5.
assert np.array_equal(sq[::4,::4,::4]%16,np.zeros_like(sq[::4,::4,::4]))
for u,v in zip(large,small):
    np.testing.assert_allclose(8*u[::16],v,rtol=1e-11,atol=0)

def evaluate(a,step):
    # Evaluate the inverse Fourier sum on the mask at 25/256 Mpc/h spacing.
    # js already counts modes in units of the large box fundamental.
    js=idx[::step]
    ms=[np.exp(2j*np.pi*np.outer(x/(4*N),js)) for x,_ in coord]
    z=ms[2][:,len(js)//2:].copy()
    z[:,1:]*=2
    y=np.tensordot(ms[0],a,axes=(1,0))
    y=np.tensordot(y,ms[1].T,axes=(1,0))
    cube=(y.swapaxes(1,2)@z.T).real
    return cube[sub]

def verify(a,step,values):
    grid=np.zeros((N,N,129),complex)
    j=idx[::step]//step
    grid[np.ix_(j,j,np.arange(len(j)//2+1))]=a
    raw=irfftn(grid)*N**3
    take=(d%(4//step)==0).all(axis=1)
    assert take.sum()>50
    np.testing.assert_allclose(values[take],raw[tuple((d[take]//(4//step)).T)],atol=1e-15,rtol=1e-10)

def top(x):
    return np.argsort(-x)[:152]
rows=[]
for seed in range(8):
    w=rfftn(np.random.default_rng([20261218,293,seed]).standard_normal((N,)*3))[ix]/N**1.5
    vals=[]
    for u,v in zip(large,small):
        a=w*u[sq]
        b=w[::4,::4,::4]*v[sq[::4,::4,::4]//16]
        np.testing.assert_allclose(a[::4,::4,::4]*8,b,rtol=1e-10,atol=1e-17)
        big=evaluate(a,1)
        tiny=evaluate(b,4)
        a[sq<16]=0
        short=evaluate(a,1)
        if seed==0:
            verify(a,1,short)
            verify(b,4,tiny)
        vals.append([big,short,tiny])
    for j,case in enumerate(['100','100_short','25']):
        q,l=[x[j] for x in vals]
        r=np.corrcoef(q,l)[0,1]
        def proj(x,y):
            return np.mean((x-x.mean())*(y-y.mean()))/(q.std()*l.std())
        long_q=q-vals[0][1] if j==0 else np.zeros_like(q)
        np.testing.assert_allclose(proj(long_q,l)+proj(q-long_q,l),r,atol=1e-12)
        rows.append(dict(seed=seed,case=case,r=r,q_std=q.std(),lcdm_std=l.std(),
                         long_q_term=proj(long_q,l),overlap=len(np.intersect1d(top(q),top(l)))))
    print('verified draw',seed,flush=True)
with open('sites.csv','x') as f:
    writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
for case in ('100','100_short','25'):
    t=[r for r in rows if r['case']==case]
    print(case,'negative correlations',sum(r['r']<0 for r in t))
    for name in ('r','q_std','lcdm_std','long_q_term','overlap'):
        print(name,np.quantile([r[name] for r in t],[0,.5,1]))
