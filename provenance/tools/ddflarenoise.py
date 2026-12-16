"""Paired recovery of fixed halo profiles through two DDO 154 gas geometries."""
from pathlib import Path
import sys
import json
import csv
import numpy as np
from scipy.ndimage import map_coordinates
from astropy.io import fits
from ddmock import (inspect, footprint, library, KPC, MAPS, read_map, axes, PA,
                    source, spread, HI_MASS_PER_FLUX, DISTANCE, HALVES, NODES,
                    covariance, classify, N, solve)
from ddflareproj import column
from ddflare import flare, write
from ddslope import features

CAPS = (.01,.03,.05,.10,.20)
HEIGHTS = (.2,.65)
TAGS = ('sparc_m_l_0p5','KINGFISH','zhang_photometry')


def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


def forecasts(folder,info,mask,x,op,edges,grid,va,refits=(),extra=None):
    gas = np.loadtxt('hi_profile_code.dat',skiprows=1)
    cfg = json.loads(Path('source_contract.json').read_text())
    maps = []
    for file,rec in zip(MAPS,info['files'],strict=True):
        _,(east,north),_,area = read_map(folder/file)
        a,b,angle = rec['beam_deg']
        maps.append((*axes(east[mask],north[mask],PA),(3600*a,3600*b,angle-PA),area))
    fields,discs,models,check = map(read,('forces','curves','residuals','rings'))
    def array(rows,key):
        np.testing.assert_allclose([float(x['radius_kpc']) for x in rows],NODES*KPC)
        return np.array([float(x[key]) for x in rows])
    base = {}
    for tag in TAGS:
        f = [r for r in fields if r['anchor']==tag and r['mesh']=='1024']
        avg = float(f[0]['mean_kpc'])
        dark = {}
        for h in HEIGHTS:
            old = array([r for r in discs if r['anchor']==tag and float(r['height'])==h
                         and r['limit']=='4'],'baryon_kms')**2
            for cap in CAPS:
                subset = [r for r in models if r['anchor']==tag and float(r['height'])==h
                          and float(r['cap'])==cap]
                halo = array(subset,'model_kms')**2-old
                assert np.all(halo>0) and np.all(np.diff(NODES*halo)>0)
                dark[h,cap] = halo
        for geometry in ('fixed','flare'):
            b = array(f,'B_'+geometry)**2
            curves = {(0,0):array(f,'Q_'+geometry)**2}
            curves.update({k:b+d for k,d in dark.items()})
            if refits:
                for cap in CAPS:
                    subset = [row for row in refits if row['anchor']==tag and
                              row['geometry']==geometry and float(row['cap'])==cap]
                    np.testing.assert_allclose(array(subset,'qumond_kms')**2,curves[0,0],rtol=1e-12)
                    model = array(subset,'model_kms')**2
                    assert np.all(model>b) and np.all(np.diff(NODES*(model-b))>0)
                    curves['refit',cap] = model
            if extra is not None:
                for key,model in extra.get((tag,geometry),{}).items():
                    assert key not in curves and model.shape==NODES.shape and np.all(model>0)
                    curves[key] = model
            for key,model in curves.items():
                image,n,step = source(gas,cfg,model,va,edges,grid)
                t = np.arange(-n,n+1)*step
                radius = np.hypot(t[None,:],t[:,None]/np.cos(np.radians(67.9)))*KPC
                height = flare(radius) if geometry=='flare' else np.full_like(radius,avg)
                layers = column(image.reshape(4,*radius.shape),step,height).reshape(image.shape)
                stats = np.empty((2,2,23))
                for i,(u,v,beam,area) in enumerate(maps):
                    def sample(layer):
                        return map_coordinates(spread(layer,step,0,beam),[n+v/step,n+u/step],
                                               order=1,mode='constant',cval=np.nan)
                    factor = area*(1000*KPC)**2/(HI_MASS_PER_FLUX*DISTANCE**2)
                    for j,(flux,moment) in enumerate(layers):
                        a,m = sample(flux),sample(moment)
                        assert np.all(a>0)
                        stats[j,i] = factor*np.r_[a@op,m@x]
                        fit = solve(stats[j,i])
                        np.testing.assert_allclose(fit,np.linalg.solve((x.T*a)@x,x.T@m),atol=1e-9)
                        if key==(0,0):
                            expected = [float(r['base_kms'])+float(r['joint_delta'])*(geometry=='flare')
                                        for r in check if r['anchor']==tag and r['image']==MAPS[i]
                                        and int(r['window'])==HALVES[j]]
                            np.testing.assert_allclose(np.hypot(fit[1:],va[2:9]),expected,rtol=1e-10)
                base[tag,geometry,key] = stats
    return base


def run(folder,refits=(),audit_block=None,extra=None):
    info = inspect(folder)
    grid,edges = [np.array(info[k])-375 for k in ('velocity_kms','edges_kms')]
    _,w,va = library(KPC,np.loadtxt('iorio.txt'))
    slope = features(w)['slope']
    mask,rings,axis = footprint(folder)
    x = np.column_stack([np.ones(len(axis)),axis[:,None]*(rings[:,None]==np.arange(7))])
    op = np.column_stack([x,x[:,1:]**2])
    base = forecasts(folder,info,mask,x,op,edges,grid,va,refits,extra)
    assert len(base)==(96 if refits else 66)+sum(len(v) for v in (extra or {}).values())
    rng = np.random.default_rng(1763342)
    rows = []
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
                # Reuse identical noise across geometries, independent between classes.
                noises = [((rng.normal(size=(N,len(d)))*np.sqrt(d.clip(0)))@u.T).reshape(N,2,23)
                          for _ in range(2)]
                for (tag,geometry,key),stats in base.items():
                    # Each pair is indexed by family and energy cap, zero for QUMOND.
                    fit = solve(stats[j]+noises[int(key[1]!=0)])[...,1:]
                    assert fit.min()>0
                    data[tag,geometry,key,side] = np.log10(fit**2+va[2:9]**2)@slope.T
            if audit_block is not None:
                audit_block(half,block,data)
            for h in ((*HEIGHTS,'refit') if refits else HEIGHTS):
                for cap in CAPS:
                    for tag in TAGS:
                        for i,label in enumerate(('natural','robust')):
                            for train,test in [('low','high'),('high','low')]:
                                for a,b in [('fixed','fixed'),('flare','flare'),('fixed','flare')]:
                                    rates = classify(*(data[tag,geom,k,side][:,i]
                                        for geom,side in [(a,train),(b,test)] for k in [(0,0),(h,cap)]))
                                    rows.append([half,block,h,cap,tag,label,train,test,a,b,*rates])
    if refits:
        assert len(rows)==3240
        return rows
    assert len(rows)==2160
    write('cases','window block parent_height parent_cap anchor image train test train_geometry test_geometry Q_correct Q_wrong H_correct H_wrong pass',rows)
    totals = []
    for k in sorted({(r[3],r[5]) for r in rows}):
        sub = [r for r in rows if (r[3],r[5])==k]
        def outcomes(a,b):
            return {tuple(r[:8]):r[-1] for r in sub if r[8:10]==[a,b]}
        fixed,flared,cross = outcomes('fixed','fixed'),outcomes('flare','flare'),outcomes('fixed','flare')
        assert fixed.keys()==flared.keys()==cross.keys() and len(fixed)==72
        totals.append([*k,sum(fixed.values()),sum(flared.values()),sum(cross.values()),
                       sum(fixed[i] and not flared[i] for i in fixed),
                       sum(flared[i] and not fixed[i] for i in fixed)])
    write('summary','parent_cap image fixed flared fixed_on_flared lost gained',totals)


if __name__=='__main__':
    run(Path(sys.argv[1]))
