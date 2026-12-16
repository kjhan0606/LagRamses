"""Pilot recovery of the two pre-existing DDO 154 bends from synthetic H I."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from scipy.special import ndtr
from scipy.ndimage import map_coordinates
from ddo154_cube_noise import inspect
from ddo154_ring_noise import footprint, covariance
from ddo154_response import library, NODES
from ddo154_moments import velocity, load_profile
from ddo154_hi_annuli import MAPS, HI_MASS_PER_FLUX, read_map
from ddo154_sky import DISTANCE, KPC, PA, axes, project, spread
from ddrefit import solve

HALVES = (65,80)
N = 8192


def source(gas,contract,model,va,edges,grid):
    step = 1.5
    c,s = np.cos(np.radians(67.9)),np.sin(np.radians(67.9))
    lo,hi = [contract['gas_taper_'+key+'_code'] for key in ('start','end')]
    n = int(np.ceil(max(hi*64/KPC,370)/step))
    t = np.arange(-n,n+1)*step
    r = np.hypot(t[None,:],t[:,None]/c)
    rad = r*KPC/64
    sigma = np.interp(rad,*gas.T)*np.clip((hi-rad)/(hi-lo),0,1)
    sigma /= c*contract['surface_density_to_code_per_msun_pc2']*contract['gas_helium_factor']
    inside = sigma>0
    assert np.all(model>va**2)
    v,_ = velocity(r,t[None,:],s,(NODES,np.sqrt(model-va**2),np.ones(12)))
    _,width = velocity(r,t[None,:],s,load_profile('iorio.txt'))
    mu,sd = v[inside],width[inside]
    assert sd.min()>0
    # Integrate the same channels before linear spatial convolution.
    # This commutes with the mask because both windows are spatially fixed.
    sums = np.zeros((2,2,len(mu)))
    high = ndtr((edges[0]-mu)/sd)
    for centre,edge in zip(grid,edges[1:]):
        low = ndtr((edge-mu)/sd)
        for j,half in enumerate(HALVES):
            if abs(centre)<=half:
                sums[j,0] += high-low
                sums[j,1] += centre*(high-low)
        high = low
    assert np.all(sums[0,0]<=sums[1,0]+1e-12) and np.max(sums[:,0])<1+1e-12
    layers = np.zeros((2,2,*r.shape))
    layers[:,:,inside] = sums*sigma[inside]
    return layers,n,step


def mocks(folder,info,mask,x,op,grid,edges,cases,va):
    gas = np.loadtxt('hi_profile_code.dat',skiprows=1)
    maps = []
    for file,record in zip(MAPS,info['files']):
        _,(east,north),_,area = read_map(folder/file)
        a,b,pa = record['beam_deg']
        maps.append((*axes(east[mask],north[mask],PA),(3600*a,3600*b,pa-PA),area))
    results = {}
    for h,path in ((.2,'source_contract.json'),(.65,'thick.json')):
        contract = json.loads(Path(path).read_text())
        assert contract['gas_exp_scaleheight_code']*64==h
        scale = h*np.sin(np.radians(67.9))/KPC
        for name,model in cases[h,64,1024].items():
            layers,n,step = source(gas,contract,model,va,edges,grid)
            stats = np.empty((2,2,23))
            for i,(u,v,beam,area) in enumerate(maps):
                def sample(a):
                    return map_coordinates(spread(a,step,scale,beam),
                        [n+v/step,n+u/step],order=1,mode='constant',cval=np.nan)
                ref = project(gas,contract,67.9,beam,step,u,v)
                factor = area*(1000*KPC)**2/(HI_MASS_PER_FLUX*DISTANCE**2)
                for j,(flux,moment) in enumerate(layers):
                    f,m = sample(flux),sample(moment)
                    assert np.all(f>0) and np.all(f<=ref+1e-9)
                    stats[j,i] = factor*np.r_[f@op,m@x]
                    direct = np.linalg.solve((x.T*f)@x,x.T@m)
                    np.testing.assert_allclose(solve(stats[j,i]),direct,atol=1e-9)
            results[h,name] = stats
    return results


def classify(q,n,qtest,ntest):
    # Larger score favours Q. Train both direction and cuts on one wing only.
    pooled = np.atleast_2d(np.cov(q.T)+np.cov(n.T))
    direction = np.linalg.solve(pooled,q.mean(0)-n.mean(0))
    midpoint = .5*(n.mean(0)+q.mean(0))@direction
    upper = max(midpoint,np.quantile(n@direction,.96))
    lower = min(midpoint,np.quantile(q@direction,.04))
    a,b = qtest@direction,ntest@direction
    qc,qw,nc,nw = (a>upper).mean(),(a<lower).mean(),(b<lower).mean(),(b>upper).mean()
    assert qc+qw<=1 and nc+nw<=1
    return [qc,qw,nc,nw,int(min(qc,nc)>=.8 and max(qw,nw)<=.05)]

def simulations(folder,extend=None):
    info = inspect(folder)
    grid = np.array(info['velocity_kms'])-375
    edges = np.array(info['edges_kms'])-375
    cases,w,va = library(KPC,np.loadtxt('iorio.txt'))
    if extend is not None:
        extend(cases)
    extra_rng = np.random.default_rng(1762663)
    mask,rings,axis = footprint(folder)
    x = np.column_stack([np.ones(len(axis)),axis[:,None]*(rings[:,None]==np.arange(7))])
    op = np.column_stack([x,x[:,1:]**2])
    base = mocks(folder,info,mask,x,op,grid,edges,cases,va)
    rng = np.random.default_rng(1762627)
    for j,half in enumerate(HALVES):
        use = abs(grid)<=half
        v,dv = grid[use],-np.diff(edges)[use]
        responses = {}
        for side,sign in [('low',-1),('high',1)]:
            idx = np.flatnonzero((sign*grid>=90)&(sign*grid<=115))
            assert len(idx)>=7 and not use[idx].any()
            rr = []
            for record in info['files']:
                with fits.open(folder/record['file'],memmap=True) as f:
                    p = np.stack([f[0].data[0,k][mask] for k in idx]).astype(float)
                rr.append(np.concatenate([(p@op)[:,None,:]*dv[None,:,None],
                                          (p@x)[:,None,:]*(dv*v)[None,:,None]],axis=2))
            responses[side] = np.concatenate(rr,axis=2)
        for block in (1,3,5):
            data = {}
            for side,r in responses.items():
                d,u = np.linalg.eigh(covariance(r,block))
                assert d[0]>-1e-10*d[-1]
                for (h,name),t in base.items():
                    generator = extra_rng if isinstance(name,tuple) else rng
                    noise = ((generator.normal(size=(N,len(d)))*np.sqrt(d.clip(0)))@u.T).reshape(N,2,23)
                    fitted = solve(t[j]+noise)[...,1:]
                    assert fitted.min()>0
                    data[h,name,side] = np.log10(fitted**2+va[2:9]**2)
            yield half,block,w,data


def main(folder):
    rows = []
    for half,block,w,raw in simulations(folder):
        data = {k:v@w.T for k,v in raw.items()}
        for train,test in [('low','high'),('high','low')]:
            for h in (.2,.65):
                for anchor in ('sparc_m_l_0p5','zhang_photometry'):
                    for label,s in [('NA',slice(0,1)),('R',slice(1,2)),('paired',slice(2))]:
                        samples = [data[h,name,side][:,s].reshape(N,-1)
                                   for side in (train,test) for name in ('qumond',anchor)]
                        rows.append([half,block,train,test,h,anchor,label,*classify(*samples)])
    assert len(rows)==144
    with open('summary.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('half block train test height anchor mode Q_correct Q_wrong N_correct N_wrong pass'.split())
        out.writerows(rows)
    for label in ('NA','R','paired'):
        z = np.array([r[7:] for r in rows if r[6]==label])
        print(label,'passed',z[:,4].sum(),'of',len(z),'minimum',z.min(0),'maximum',z.max(0),
              'best weaker recovery',np.minimum(z[:,0],z[:,2]).max())


if __name__=='__main__':
    main(Path(sys.argv[1]))
