"""Compare monopoles across the frozen IC selection and audit TSC against raw particles."""
from pathlib import Path
import json
import runpy
import h5py
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import ndtr
from scipy.stats import ncx2

s=runpy.run_path(str(Path(__file__).with_name('peak_gauss_total.py')))
n,r,w,unit,meta,rhs,extra,centre=(s[k] for k in ('n','r','w','unit','meta','rhs','extra','centre'))
assert s['mode']=='parent'
groups=dict(np.load('sites.npz',allow_pickle=False))
assert {k:len(v) for k,v in groups.items()}==dict(q=54,l=13610,random=8192)
assert np.array_equal(groups['l'][11234],centre)
rng=np.random.default_rng(20261219)
audit={k:np.sort(rng.choice(len(groups[k]),min(128,len(groups[k])),replace=False)) for k in ('l','q','random')}
with h5py.File('data.h5') as h:
    p=h['particles']
    x=np.column_stack([p[f'x_{j}'][:] for j in (1,2,3)]).astype(float)*n%n
    m=p['mass'][:].astype(float)
    assert len(m)==n**3 and m.min()>0 and np.all(p['ptypep'][:]==0)
total=m.sum()
np.testing.assert_allclose(total+meta['gas_mass_code'],1.,rtol=2e-6)
tree=cKDTree(x,boxsize=n)
grid=np.zeros_like(rhs)
for i in range(0,len(x),262144):
    pos=x[i:i+262144]
    cell=np.floor(pos).astype(int)
    u=pos-cell-.5
    weights=(.5*(.5-u)**2,.75-u*u,.5*(.5+u)**2)
    for a,b,c in np.ndindex(3,3,3):
        ix=tuple(((cell+[a-1,b-1,c-1])%n).T)
        np.add.at(grid,ix,m[i:i+len(pos)]*weights[a][:,0]*weights[b][:,1]*weights[c][:,2])
np.testing.assert_allclose(grid.sum(),total,rtol=1e-12)
coef=1.5*meta['omega_m']*meta['aexp']
grid=(grid*n**3-total)*coef
factor=unit/(4*np.pi*(r/n)**2)
off=np.indices((49,)*3).reshape(3,-1)-24
off=off[:,(off**2).sum(0)<=24**2]
d2=(off**2).sum(0)
sigmas=(1.,1.5,2.)
def kernels(var):
    return np.array([ncx2.cdf((r[:,None]**2)/(a*a-var),3,np.arange(577)/(a*a-var)) for a in sigmas])
raw,matched=kernels(0),kernels(.25)

def direct(xyz):
    c=xyz+.5
    ii=np.array(tree.query_ball_point(c,24.))
    d=np.linalg.norm((x[ii]-c+n/2)%n-n/2,axis=1)
    out=[]
    for a in sigmas:
        mask=d<=4+10*a
        u=d[mask]/a
        z=np.maximum(u,1e-7)
        mass=m[ii[mask]]
        values=[]
        for v in r/a:
            frac=ndtr(v-u)-ndtr(-v-u)+np.exp(-.5*(v-z)**2)*np.expm1(-2*v*z)/(np.sqrt(2*np.pi)*z)
            values.append(frac@mass)
        out.append((np.array(values)-total*4*np.pi/3*(r/n)**3)*coef*factor)
    return np.array(out)
np.testing.assert_allclose(direct(centre),s['data'][:,2].reshape(3,-1),rtol=1e-10,atol=1e-24)

def profiles(xyz):
    idx=tuple((xyz[:,None]+off)%n)
    gas,phantom,dm=[np.bincount(d2,weights=f[idx])/n**3 for f in (rhs,extra,grid)]
    g=raw@gas*factor
    return g,g+(raw@phantom)*factor,g+(matched@dm)*factor

def measures(l,q):
    inner=r<=2
    alpha=np.maximum(0,((l*q*w)[...,inner]).sum(-1))/(l*l*w)[...,inner].sum(-1)
    err=q-alpha[...,None]*l
    outer=np.sqrt((err**2*w)[...,~inner].sum(-1)/(q**2*w)[...,~inner].sum(-1))
    inward=((q>0)&(l>0)).all(-1)
    return np.stack([alpha,outer,err[...,-1],inward],axis=-1)
g,q,l=profiles(centre)
np.testing.assert_allclose(l,np.loadtxt('total.tsv')[:,-1].reshape(3,-1),rtol=1e-10,atol=1e-24)
np.testing.assert_allclose(q,np.loadtxt('total.tsv')[:,4].reshape(3,-1),rtol=1e-10,atol=1e-24)

def stats(t):
    inside=t[t[:,3]>0]
    def report(v):
        return dict(n=len(v),outer=np.percentile(v[:,1],[10,50,90]).tolist(),
                    positive=int(sum(v[:,2]>0)),median_scale=float(np.median(v[:,0]))) if len(v) else dict(n=0)
    return dict(all=report(t),inward=report(inside))
report={}
records={}
for name in ('q','l','random'):
    coords=groups[name]
    gas,q,l=np.stack([profiles(xyz) for xyz in coords],axis=1)
    sample=audit[name]
    direct_l=gas[sample]+np.stack([direct(coords[i]) for i in sample])
    t=measures(l,q)
    d=measures(direct_l,q[sample])
    assert np.isfinite(t).all() and np.isfinite(d).all()
    records.update({name+'_xyz':coords,name+'_tsc':t,name+'_index':sample,name+'_direct':d})
    report[name]=[]
    for j in range(3):
        diff=np.abs(t[sample,j,1]-d[:,j,1])
        both=(t[sample,j,3]>0)&(d[:,j,3]>0)
        report[name].append(dict(sigma=sigmas[j],tsc=stats(t[:,j]),direct=stats(d[:,j]),
            paired_inward=int(sum(both)),paired_diff=np.percentile(diff[both],[50,90]).tolist() if both.any() else [],
            paired_sign_flips=int(sum(t[sample,j,2][both]*d[:,j,2][both]<0))))
np.savez_compressed('metrics.npz',**records)
Path('groups.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
