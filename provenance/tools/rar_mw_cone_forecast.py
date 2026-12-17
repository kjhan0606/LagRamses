"""Blind reflected-window force cone test with an unknown common frame acceleration."""
from functools import partial
from itertools import product
from pathlib import Path
import csv
import json
import os

import numpy as np

from rar_halo_cone import angle_bound
from rar_isoquad import Sphere, check_projection, test_axis
from rar_mw_vertical import POWER_THRESHOLD, baryon_models
from rar_mw_vertical_window_search import HALF, PAD, alternate_baryons, footprints, quadrature

GRIDS={'medium':(256,384,512,16),'fine':(512,768,1024,24)}
WEIGHT_HEIGHTS={'uniform':None,'thin':.3,'thick':.9}
FLOORS=(.4,.6,.7,.8,.9,1.)
OFFSETS=(0.,.25,.5,1.)


def limits(window,q,d):
    """Conservative inclination extrema on the complete padded support."""
    R,z=window; w=HALF+PAD
    minimum_s=np.hypot(R-w,z-w)
    if d>=minimum_s or z<=w:
        raise ValueError('Cone requires a positive height and bounded displacement')
    half=angle_bound(q)+np.arcsin(d/minimum_s)
    lower=np.arctan2(z-w,R+w)-half
    upper=np.arctan2(z+w,R-w)+half
    if upper>=np.pi or upper-lower>=np.pi or half>=np.pi/2:
        raise ValueError('The padded support does not define an acute local cone')
    return lower,upper


def witness_coefficients(upper,lower):
    """Positive multiple of the difference of lower and upper frame bounds."""
    if not (0<upper<np.pi and 0<lower<np.pi/2):
        raise ValueError('The two windows require a finite lower and upper bound')
    su,sl=np.sin(upper),np.sin(lower)
    a=su*sl
    return np.array([[-a,np.cos(upper)*sl],[a,-su*np.cos(lower)]])


def validate_witness():
    # Exact positive mixture of offset uniform spheres. Reflection uses the
    # same weights above and below, and the same azimuth samples in both windows.
    # The common arbitrary acceleration cancels from the witness.
    windows=((9.,1.5),(8.,2.5)); q=.9; d=.25
    upper=limits(windows[0],q,d)[1]; lower=limits(windows[1],q,d)[0]
    coeff=witness_coefficients(upper,lower)
    rng=np.random.default_rng(20261217)
    centres=rng.normal(size=(8,3)); centres*=rng.uniform(0,d,size=(8,1))/np.linalg.norm(centres,axis=1)[:,None]
    radii=rng.uniform(.5,15.,size=8); mass=rng.uniform(.1,2.,size=8)
    estimates=[]; shifted=[]; shift=np.array([11.,-5.,2.])
    for R,z in windows:
        samples=[]; modified=[]
        for r,h,phi in product((R-.2,R+.2),(z-.2,z+.2),(-.05,0.,.05)):
            radial=np.array([np.cos(phi),np.sin(phi),0.])
            paired=[]; paired_shift=[]
            for sign in (-1,1):
                position=radial*r+np.array([0.,0.,sign*h])
                diff=position-centres
                force=np.sum(mass[:,None]*diff/np.maximum(radii,np.linalg.norm(diff,axis=1))[:,None]**3,axis=0)
                paired.append((force@radial,sign*force[2]))
                paired_shift.append(((force+shift)@radial,sign*(force+shift)[2]))
            samples.append(np.mean(paired,axis=0)); modified.append(np.mean(paired_shift,axis=0))
        estimates.append(np.mean(samples,axis=0)); shifted.append(np.mean(modified,axis=0))
    margin=np.sum(coeff*estimates)
    assert margin<=0
    np.testing.assert_allclose(np.sum(coeff*shifted),margin,rtol=0.,atol=1.e-14)
    return float(margin)


def sources():
    result={name:model.source for name,model in baryon_models().items()}
    result['local_mckee_plus_bulge']=alternate_baryons
    for key,value in (('gas_factor',.9),('gas_factor',1.1),('stellar_factor',.93),('stellar_factor',1.07)):
        result[f'local_{key}_{value}']=partial(alternate_baryons,**{key:value})
    assert len(result)==18
    return result


def fields(windows,models,reference):
    values={}; rows=[]; residuals=[]
    lookup={(r['model'],r['weight'],float(r['radius_kpc']),float(r['height_kpc'])):(float(r['baryon']),float(r['excess']))
            for r in reference if r['grid']=='fine'}
    for label,(ell,nmu,perlog,order) in GRIDS.items():
        sphere=Sphere(ell,nmu,perlog,(-8,6))
        test_axis(sphere,np.array(windows)[:,0],np.array(windows)[:,1])
        rr,zz,base=quadrature(windows,order)
        weights={}
        for name,h in WEIGHT_HEIGHTS.items():
            w=base if h is None else base*np.exp(-rr/2.35-zz/h)
            weights[name]=w/w.sum(axis=1,keepdims=True)
        radius,height=rr.ravel(),zz.ravel()
        all_bar=[]; all_total=[]
        for name,source in models.items():
            newton=sphere.newton(source); excess=sphere.excess(newton)
            sampled=[]
            for field in (newton,excess):
                pieces=[np.column_stack(sphere.force(field,radius[i:i+4096],height[i:i+4096]))
                        for i in range(0,len(radius),4096)]
                sampled.append(np.concatenate(pieces).reshape(*rr.shape,2))
            sampled=np.array(sampled)
            if not np.isfinite(sampled).all(): raise ValueError('Invalid field sample')
            bar=[]; total=[]
            for key,w in weights.items():
                mean=np.sum(sampled*w[None,:,:,None],axis=2)
                bar.append(mean[0]); total.append(mean[0]+mean[1])
                vertical=np.sum(sampled[:,:,:,1]/zz[None,:,:]*w[None,:,:],axis=2)
                for i,(R,z) in enumerate(windows):
                    rows.append(dict(grid=label,model=name,weight=key,R=R,z=z,
                        baryon_X=float(mean[0,i,0]),baryon_Y=float(mean[0,i,1]),
                        total_X=float(total[-1][i,0]),total_Y=float(total[-1][i,1])))
                    if label=='fine' and (name,key,R,z) in lookup:
                        diff=float(np.max(abs(vertical[:,i]-lookup[name,key,R,z])))
                        residuals.append(diff)
            all_bar.append(bar); all_total.append(total)
            print(label,name,'sampled',len(windows),'windows',flush=True)
        values[label]=(np.array(all_bar),np.array(all_total))
    assert len(residuals)==len(lookup) and max(residuals)<1.e-8, (len(residuals),len(lookup),max(residuals))
    return values,rows,max(residuals)


def score_pair(values,i,j,coeff,mode):
    gap_min=np.inf; score_min=np.inf; gap_max=-np.inf
    for bar,total in values.values():
        for wi,wj in product(range(len(WEIGHT_HEIGHTS)),repeat=2):
            b=bar[:,wi,i,:]@coeff[0]+bar[:,wj,j,:]@coeff[1]
            t=total[:,wi,i,:]@coeff[0]+total[:,wj,j,:]@coeff[1]
            norm=POWER_THRESHOLD*np.sqrt(np.sum((total[:,wi,i,:]*coeff[0])**2,axis=1)
                                       +np.sum((total[:,wj,j,:]*coeff[1])**2,axis=1))
            if min(norm)<=0: raise ValueError('Nonpositive conditional error norm')
            gap=t-b if mode=='paired' else t-max(b)
            gap_min=min(gap_min,float(min(gap))); gap_max=max(gap_max,float(max(gap)))
            score_min=min(score_min,float(min(gap/norm)))
    return gap_min,gap_max,score_min


def assess(families,windows,values):
    rows=[]; summaries=[]
    for footprint,positions in families.items():
        for q,d in product(FLOORS,OFFSETS):
            bounds={p:limits(p,q,d) for p in positions}
            for mode in ('paired','independent'):
                choices=[]
                for p,t in product(positions,repeat=2):
                    if p==t or bounds[t][0]<=0: continue
                    coeff=witness_coefficients(bounds[p][1],bounds[t][0])
                    lo,hi,score=score_pair(values,windows.index(p),windows.index(t),coeff,mode)
                    item=dict(footprint=footprint,q_floor=q,offset_kpc=d,subtraction=mode,
                              p_R=p[0],p_z=p[1],t_R=t[0],t_z=t[1],
                              upper_p_deg=float(np.degrees(bounds[p][1])),lower_t_deg=float(np.degrees(bounds[t][0])),
                              min_margin=lo,max_margin=hi,worst_fractional_precision=score)
                    choices.append(item); rows.append(item)
                best=max(choices,key=lambda c:c['worst_fractional_precision']) if choices else None
                summaries.append(dict(footprint=footprint,q_floor=q,offset_kpc=d,subtraction=mode,
                                      eligible=len(choices),positive=sum(c['min_margin']>0 for c in choices),best=best))
    return rows,summaries


def write_csv(path,rows):
    with Path(path).open('x') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n'); writer.writeheader(); writer.writerows(rows)


def main():
    if not __debug__ or 'SLURM_JOB_ID' not in os.environ:
        raise RuntimeError('Use Grammar with assertions')
    validation=validate_witness()
    families=footprints()
    windows=sorted(set(p for positions in families.values() for p in positions))
    models=sources(); check_projection()
    with Path('force_validation.csv').open() as f: reference=list(csv.DictReader(f))
    values,rows,error=fields(windows,models,reference)
    pairs,summary=assess(families,windows,values)
    write_csv('force_components.csv',rows); write_csv('witnesses.csv',pairs)
    result={'synthetic_null_margin':validation,'prior_vertical_reference_error':error,'models':list(models),
            'hemisphere_and_azimuth_assumption':'Equal reflected weights; common normalized first azimuth moments; matched weights for total and subtraction.',
            'grid_and_weight_robustness':'Every reported margin is minimized over both grids and all 9 pairs of positive tracer weights.',
            'results':summary}
    Path('summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for s in summary:
        if s['subtraction']=='independent': print(s,flush=True)


if __name__=='__main__': main()
