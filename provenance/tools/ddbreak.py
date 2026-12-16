"""DDO 154 radial stellar-profile sensitivity at fixed stellar mass."""
import csv
import json
from pathlib import Path

import numpy as np
from ddcap import optimize, read
from ddflare import flare, solve, write
from ddflarefit import Prefix
from ddwork import evaluate

TAG = 'zhang_photometry'


def shape(cfg):
    # Zhang et al. 2012 Table 3, https://arxiv.org/pdf/1111.3363#page=17
    h1,h2,rb = np.array([1.,.49,.68])*cfg['distance_mpc']/3.70
    x = np.r_[np.linspace(0,rb,65),np.linspace(rb,rb+16*h2,641)[1:]]
    s = np.exp(-np.minimum(x,rb)/h1-np.maximum(x-rb,0)/h2)
    # Exact integral of r times the linearly interpolated source.
    area = 2*np.pi*np.sum(np.diff(x)*((2*x[:-1]+x[1:])*s[:-1]+(x[:-1]+2*x[1:])*s[1:])/6)
    exact = 2*np.pi*(h1**2+np.exp(-rb/h1)*(h2-h1)*(rb+h1+h2))
    np.testing.assert_allclose(area,exact,rtol=6e-5)
    unit = cfg['surface_density_to_code_per_msun_pc2']
    s *= cfg['stellar_mass_msun']*unit/(area*1e6)
    return np.column_stack((x/64,s))


def equal_grid_mass(stars,mesh,cfg,target):
    x = (np.arange(mesh//2)+.5)/mesh
    v = np.interp(np.hypot(x[:,None],x[None,:]),*stars.T,right=0)
    unit = cfg['unit_density_g_cm3']*cfg['unit_length_cm']**3/1.98847e33
    scale = target/(4*v.sum()*unit/mesh**2)
    assert abs(scale-1)<.005
    return stars*np.array([1,scale]),scale


def main():
    cfg = json.loads(Path('source_contract.json').read_text())
    original = np.loadtxt('original.dat',skiprows=1)
    gas = np.loadtxt('hi_profile_code.dat',skiprows=1)
    ms = .835e7*(cfg['distance_mpc']/3.7)**2
    old = [r for r in read('forces') if r['anchor']==TAG]
    prior = [r for r in read('old_fits') if r['anchor']==TAG and r['geometry']=='flare']
    assert len(prior)==5 and len(old)==24
    starts = {r['case']:r for r in read('scan') if r['anchor']==TAG and r['height']=='0.2'}
    profiles = {'sparc':original,'broken':shape(cfg)}
    fields, grids = {}, []
    r = np.array([float(x['radius_kpc']) for x in old[:12]])
    np.testing.assert_allclose(r,4040*np.pi/648000*np.arange(60,391,30))
    avg = float(old[0]['mean_kpc'])
    ml = float(old[0]['ml'])
    np.testing.assert_allclose(ml*cfg['stellar_mass_msun']/.5,ms)
    with open('fits_new.csv','w') as f,open('speeds.csv','w') as g:
        a,b = [csv.writer(o,lineterminator='\n') for o in (f,g)]
        a.writerow(['profile',*list(prior[0])[1:]])
        b.writerow('profile anchor cap radius_kpc qumond_kms model_kms difference_kms'.split())
        for label,stars in profiles.items():
            for mesh in (512,1024):
                ref = [x for x in old if int(x['mesh'])==mesh]
                np.testing.assert_allclose([float(x['radius_kpc']) for x in ref],r)
                if label=='sparc':
                    control,_ = solve(cfg,stars,gas,ml,r,mesh,None)
                    np.testing.assert_allclose(control,[[float(x[k]) for x in ref]
                                                       for k in ('B_flare','Q_flare')],rtol=1e-10)
                grid,factor = equal_grid_mass(stars,mesh,cfg,cfg['stellar_mass_msun'])
                data,info = solve(cfg,grid,gas,ml,r,mesh,None)
                np.testing.assert_allclose(info[0],ms,rtol=1e-12)
                grids.append([label,mesh,factor,*info])
                fields[label,mesh] = data
            # Continuous, nominal 0.5 normalization for the work integrator.
            # optimize rescales the stellar term by ms / cfg['stellar_mass_msun'].
            np.savetxt('star_profile_code.dat',stars,header=str(len(stars)),comments='')
            optimize(avg,TAG,ms,cfg,r,*fields[label,1024],starts,Prefix(a,label),Prefix(b,label),profile=flare)
    fits = read('fits_new')
    assert len(fits)==10
    for row in fits[5:]:
        work = evaluate(dict(row,height=avg),cfg,16,gas_profile=flare)
        work[1] *= ms/cfg['stellar_mass_msun']
        np.testing.assert_allclose(work.sum()*.6/(ms*1e49),float(row['fraction']),rtol=1e-4)
    write('grid','profile mesh renorm mstar gas height column_error',grids)
    out,summary = [],[]
    for mesh in (512,1024):
        for j,radius in enumerate(r):
            out.append([mesh,radius,*fields['sparc',mesh][:,j],*fields['broken',mesh][:,j]])
    write('fields','mesh radius_kpc B_sparc Q_sparc B_broken Q_broken',out)
    for i,law in enumerate(('baryon','qumond')):
        x,y = [(fields['broken',m]-fields['sparc',m])[i,2:9] for m in (512,1024)]
        summary.append([law,np.sqrt(np.mean(y*y)),max(abs(y)),max(abs(y-x)),np.count_nonzero(x*y>0)])
    write('summary','field rms_kms peak_kms mesh_change_peak_kms same_sign',summary)
    changes = []
    for prev,s,t in zip(prior,fits[:5],fits[5:],strict=True):
        assert prev['cap']==s['cap']==t['cap'] and s['profile']=='sparc' and t['profile']=='broken'
        changes.append([s['cap'],prev['rms_kms'],s['rms_kms'],t['rms_kms'],s['core_kpc'],t['core_kpc']])
    write('comparison','cap previous_rms sparc_rms broken_rms sparc_core_kpc broken_core_kpc',changes)


if __name__=='__main__':
    main()
