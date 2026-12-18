"""Specific gas torque in periodic discrete heat kernels on a uniform mesh."""
from pathlib import Path
import runpy
import json
import numpy as np
from scipy.fft import rfftn,irfftn
from scipy.special import ive
from g434_matched_density import snapshot_density

def torque(d,g,s,sites):
    n=len(d)
    k=-2*s*s*np.sin(np.pi*np.arange(n)/n)**2
    filt=np.exp(k[:,None,None]+k[None,:,None]+k[None,None,:n//2+1])
    idx=tuple(sites.T)
    def moment(x):
        u=irfftn(filt*rfftn(x))
        m=[]
        for i in range(3):
            delta=np.eye(3,dtype=int)[i]
            m.append((u[tuple(((sites+delta)%n).T)]-u[tuple(((sites-delta)%n).T)])*.5*s*s)
        return u[idx],np.stack(m,axis=1)
    den,m=moment(d)
    assert den.min()>0
    cov=[]
    for component in g:
        a,b=moment(d*component)
        cov.append((b-m*(a/den)[:,None])/den[:,None])
    return np.stack([cov[(i+2)%3][:,(i+1)%3]-cov[(i+1)%3][:,(i+2)%3] for i in range(3)],axis=1)

def validate():
    rng=np.random.default_rng(731)
    d=rng.uniform(.9,1.1,(32,)*3)
    phi=rng.normal(size=d.shape)
    g=np.stack([np.roll(phi,1,i)-np.roll(phi,-1,i) for i in range(3)])
    p=np.array([[0,0,0],[4,17,31]])
    for s in (1,2):
        t=torque(d,g,s,p)
        np.testing.assert_allclose(t,torque(d,g+np.arange(3)[:,None,None,None],s,p),atol=2e-14)
        np.testing.assert_allclose(torque(d**0,g,s,p),0,atol=2e-14)
        x=np.indices((57,)*3).reshape(3,-1).T-28
        w=np.prod(ive(abs(x),s*s),axis=1)
        for pt,expected in zip(p,t):
            ix=tuple(((pt+x)%32).T)
            m=w*d[ix]
            y=x-np.average(x,axis=0,weights=m)
            actual=np.average(np.cross(y,g[(slice(None),)+ix].T),axis=0,weights=m)
            np.testing.assert_allclose(actual,expected,atol=1e-13)

validate()
state=runpy.run_path(str(Path(__file__).with_name('peak_fixed_source.py')))
sites=state['sites']
coords=np.vstack(list(sites.values()))
units=state['unit']*float(next(line.split('=')[1] for line in Path('l.info').read_text().splitlines()
                              if line.strip().startswith('unit_l ')))/100/256/1e6
out={}
for s in (1,2):
    fields={}
    for model,file in [('q','q.h5'),('l','data.h5')]:
        rho,_=snapshot_density(Path(file))
        rho+=1.  # snapshot_density returns the contrast.
        assert rho.min()>0 and abs(rho.mean()-1)<1e-12
        for key in (model,model+'b','ql' if model=='l' else 'lq'):
            fields[key]=torque(rho,state[key],s,coords)*units
        del rho
    assert all(np.isfinite(v).all() for v in fields.values())
    np.savez(f'torque_{s}.npz',coords=coords,**fields)
    fine=Path('mode.txt').read_text().strip()=='qfine'
    if fine:
        old=np.load(f'original/torque_{s}.npz',allow_pickle=False)
        np.testing.assert_array_equal(coords,old['coords'])
        for key in ('l','lb','ql'):
            np.testing.assert_allclose(fields[key],old[key],rtol=1e-10,atol=1e-12)
    start=0
    for sample,xyz in sites.items():
        sl=slice(start,start+len(xyz))
        start+=len(xyz)
        l,ql,lq,q=(fields[k][sl] for k in ('l','ql','lq','q'))
        if fine:
            for key in ('q','qb','lq'):
                u,v=fields[key][sl],old[key][sl]
                norm=lambda x: np.linalg.norm(x,axis=1)
                direction=np.rad2deg(np.arctan2(norm(np.cross(u,v)),np.sum(u*v,axis=1)))
                delta=norm(u-v)/norm(u)
                out[f'{sample}_{s}_dt_{key}']=dict(
                    angle_deg_p50_95=np.percentile(direction,[50,95]).tolist(),
                    relative_p50_95=np.percentile(delta,[50,95]).tolist(),
                    relative_norm=np.linalg.norm(u-v)/np.linalg.norm(u))
        gap=q-l
        gravity=((ql-l)+(q-lq))*.5
        gas=((lq-l)+(q-ql))*.5
        np.testing.assert_allclose(gravity+gas,gap,atol=1e-12,rtol=1e-10)
        norm=np.linalg.norm(gap)
        out[f'{sample}_{s}_split']=dict(
            gravity_share=np.vdot(gravity,gap)/norm**2,
            gas_share=np.vdot(gas,gap)/norm**2,
            gravity_at_l_gas=np.vdot(ql-l,gap)/norm**2,
            gravity_at_q_gas=np.vdot(q-lq,gap)/norm**2,
            interaction_over_gap=np.linalg.norm((ql-l)-(q-lq))/norm)
        for first,second in [('q','qb'),('l','lb'),('q','l'),('ql','l'),('q','lq')]:
            a,b=fields[first][sl],fields[second][sl]
            u,v=[np.linalg.norm(x,axis=1) for x in (a,b)]
            assert min(u.min(),v.min())>0
            cos=np.sum(a*b,axis=1)/(u*v)
            assert np.max(abs(cos))<1+1e-12
            angle=np.rad2deg(np.arccos(np.clip(cos,-1,1)))
            out[f'{sample}_{s}_{first}_{second}']=dict(n=len(u),median_kms2=[np.median(u),np.median(v)],
                median_ratio=np.median(u/v),angle_deg_p16_50_84=np.percentile(angle,[16,50,84]).tolist(),
                obtuse=int((cos<0).sum()),weighted_cosine=np.vdot(a,b)/np.linalg.norm(a)/np.linalg.norm(b))
Path('torque.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
