"""Separate vertical projection and force contributions for DDO 154."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from scipy.ndimage import map_coordinates
from ddmock import source, inspect, footprint, library, MAPS, PA, axes, KPC, NODES, HALVES, read_map
from ddo154_sky import spread, vertical
from ddflare import flare, write
from ddslope import features


def column(images,step,h):
    # Each emitting position distributes its flux along the minor axis using
    # its own local height. Columns are independent before the beam is applied.
    out = np.zeros_like(images)
    rows = np.arange(h.shape[0])
    sini = np.sin(np.radians(67.9))
    for j in np.flatnonzero(images[0].any(axis=0)):
        i = np.flatnonzero(images[0,:,j])
        d = abs(rows[:,None]-i)
        a = step*KPC/(sini*h[i,j])
        kernel = np.where(d==0,-np.expm1(-a/2),
                          -.5*np.exp(-(d-.5)*a)*np.expm1(-a))
        assert np.all(kernel.sum(0)<=1+1e-12)
        out[:,:,j] = images[:,i,j]@kernel.T
    return out


def run(folder):
    cfg = json.loads(Path('source_contract.json').read_text())
    gas = np.loadtxt('hi_profile_code.dat',skiprows=1)
    with open('forces.csv') as f:
        cases = [x for x in csv.DictReader(f) if x['mesh']=='1024']
    info = inspect(folder)
    edges,grid = (np.array(info[k])-375 for k in ('edges_kms','velocity_kms'))
    _,w,va = library(KPC,np.loadtxt('iorio.txt'))
    slope = features(w)['slope'][0]
    mask,rings,axis = footprint(folder)
    x = np.column_stack([np.ones(len(axis)),axis[:,None]*(rings[:,None]==np.arange(7))])
    summary,details = [],[]
    for tag in sorted({x['anchor'] for x in cases}):
        rows = [x for x in cases if x['anchor']==tag]
        np.testing.assert_allclose([float(x['radius_kpc']) for x in rows],NODES*KPC)
        average = float(rows[0]['mean_kpc'])
        models = np.array([[float(x[k]) for x in rows] for k in ('Q_fixed','Q_flare')])
        layers = []
        for model in models:
            image,n,step = source(gas,cfg,model**2,va,edges,grid)
            layers.extend(image.reshape(4,*image.shape[-2:]))
        images = np.stack(layers)
        t = np.arange(-n,n+1)*step
        radius = np.hypot(t[None,:],t[:,None]/np.cos(np.radians(67.9)))*KPC
        fixed = column(images,step,np.full_like(radius,average))
        for img,z in zip(images,fixed,strict=True):
            legacy = vertical(img,step,average*np.sin(np.radians(67.9))/KPC)
            assert abs(z-legacy).max()<=3e-8*abs(img).max()
        varying = column(images,step,flare(radius))
        for file,record in zip(MAPS,info['files'],strict=True):
            _,(east,north),_,area = read_map(folder/file)
            u,v = axes(east[mask],north[mask],PA)
            a,b,pa = record['beam_deg']
            beam = (3600*a,3600*b,pa-PA)
            def sample(layer):
                return map_coordinates(spread(layer,step,0,beam),[n+v/step,n+u/step],
                                       order=1,mode='constant',cval=np.nan)
            speed = np.empty((2,2,2,7))
            for j,cube in enumerate((fixed,varying)):
                for k in range(2):
                    for l in range(2):
                        flux,moment = [sample(z) for z in cube[4*k+2*l:4*k+2*l+2]]
                        assert np.all(flux>0)
                        fit = np.linalg.solve((x.T*flux)@x,x.T@moment)[1:]
                        assert fit.min()>0
                        speed[j,k,l] = np.hypot(fit,va[2:9])
            for l,window in enumerate(HALVES):
                base,force,proj,both = speed[:,:,l].reshape(4,7)
                delta = np.array([force-base,proj-base,both-base,both+base-force-proj])
                key = [tag,file,window]
                for i,r in enumerate(NODES[2:9]):
                    details.append([*key,r,base[i],*delta[:,i]])
                shifts = (2*np.log10(np.array([force,proj,both])/base))@slope
                summary.append([*key,*np.sqrt(np.mean(delta**2,axis=1)),*shifts])
    assert len(summary)==12 and len(details)==84
    write('summary','anchor image window force_rms projection_rms joint_rms interaction_rms force_slope projection_slope joint_slope',summary)
    write('rings','anchor image window arcsec base_kms force_delta projection_delta joint_delta interaction',details)


if __name__=='__main__':
    run(Path(sys.argv[1]))
