"""Resolve local vector mismatch into radial shell means and angular structure."""
import json
import runpy
from pathlib import Path
import numpy as np

s = runpy.run_path(str(Path(__file__).with_name('peak_zoom_field.py')))
gl,gq,gn,unit,centre = (s[k] for k in ('gl','gq','gn','unit','centre'))
offset = np.indices((9,9,9)).reshape(3,-1)-4
offset = offset[:,np.sum(offset**2,axis=0)<=16]
r2 = np.sum(offset**2,axis=0)
shells = np.unique(r2[r2>0])
counts = np.array([(r2==k).sum() for k in shells])
directions = -offset/np.sqrt(np.maximum(r2,1))
assert len(r2)==257 and counts.sum()==256 and counts[shells<=4].sum()==32
# The centre has no radial direction. Every shell cancels a constant vector.
basis = np.stack([directions*(r2==k)/np.sqrt(c) for k,c in zip(shells,counts)])
np.testing.assert_allclose(basis.sum(2),0,atol=1e-14)
B = basis.reshape(len(shells),-1)
np.testing.assert_allclose(B@B.T,np.eye(len(B)),atol=1e-14)
def project(v):
    return v.reshape(len(v),-1)@B.T

def dot(x,y):
    return np.sum(x*y,axis=tuple(range(1,x.ndim)))

def fit(x,y):
    return np.maximum(dot(x,y),0)/dot(x,x)

def norm(x):
    return np.sqrt(dot(x,x))

# Exact synthetic check with a known inward force and a uniform translation.
v = -offset[None,:,:].astype(float)+np.array([3.,2.,1.])[None,:,None]
np.testing.assert_allclose(project(v)[0],np.sqrt(shells*counts),rtol=1e-14)
np.testing.assert_allclose(fit(project(v),project(2*v)),2.)

def batch(xyz):
    ix = (slice(None),)+tuple((xyz.T[:,:,None]+offset[:,None,:])%256)
    def local(x):
        a=x[ix].transpose(1,0,2)*unit
        return a-a.mean(2,keepdims=True)
    l,q=map(local,(gl,gq))
    a=fit(l,q)
    diff=q-a[:,None,None]*l
    radial=(diff*directions).sum(1)
    tangential=diff-radial[:,None,:]*directions
    central=dot(tangential[:,:,r2==0],tangential[:,:,r2==0])
    tangential[:,:,r2==0]=0
    shell=project(diff)
    radial_fluct=radial-(shell/np.sqrt(counts))@np.array([r2==k for k in shells],float)
    parts=np.stack([dot(shell,shell),dot(radial_fluct,radial_fluct),
                    dot(tangential,tangential),central],axis=1)
    np.testing.assert_allclose(parts.sum(1),dot(diff,diff),rtol=1e-12,atol=0)
    ls,qs=project(l),project(q)
    inner=shells<=4
    beta=fit(ls,qs)
    alpha=fit(ls[:,inner],qs[:,inner])
    outer=qs[:,~inner]-alpha[:,None]*ls[:,~inner]
    mask=(np.min(ls,1)>0)&(np.min(qs,1)>0)
    table=np.column_stack([a,norm(diff)/norm(q),parts/parts.sum(1)[:,None],beta,
            norm(qs-beta[:,None]*ls)/norm(qs),alpha,norm(outer)/norm(qs[:,~inner]),mask])
    assert np.isfinite(table).all()
    return table, ls, qs

names='vector_scale vector_residual shell_share angular_radial_share transverse_share centre_share shell_scale shell_residual inner_scale outer_residual all_inward'.split()
def describe(t):
    def stats(row):
        return {k:np.percentile(v,[10,50,90]).tolist() for k,v in zip(names[:-1],row.T)}
    inward=t[t[:,-1]==1]
    return dict(n=len(t),all=stats(t),n_inward=len(inward),inward=stats(inward) if len(inward) else None)

one,l,q=batch(centre[None,:])
np.testing.assert_allclose(one[0,:2],[s['report'][4][k] for k in ('scale','residual')],rtol=1e-10)
ix=tuple((centre[:,None]+offset)%256)
gas=project(gn[(slice(None),)+ix][None,:,:]*unit)
profile=np.column_stack([np.sqrt(shells),counts,np.vstack([gas,l,q]).T/np.sqrt(counts)[:,None]])
np.savetxt('profile.tsv',profile,delimiter='\t',header='radius_cells\tcells\tgas_ms2\tlcdm_ms2\tqumond_ms2')
report=dict(target=dict(zip(names,one[0])))
if s['mode']=='parent':
    with np.load('sites.npz',allow_pickle=False) as sites:
        for name in ('l','q','random'):
            xyz=sites[name]
            t=np.vstack([batch(xyz[i:i+192])[0] for i in range(0,len(xyz),192)])
            expected=np.load(name+'_4.npy',allow_pickle=False)
            np.testing.assert_allclose(t[:,1],np.sqrt(1-np.clip(expected[:,3],0,1)**2),rtol=1e-7,atol=1e-12)
            report[name]=describe(t)
Path('shell.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
