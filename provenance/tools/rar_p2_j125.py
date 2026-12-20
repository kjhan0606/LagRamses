"""Stress the conditional J125956 predictions using only imaging-based mass profiles."""
import csv
from pathlib import Path
import os
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator

sys.path.insert(0,'.')
from rar_paper2_wallaby_force import solve as forces, PRIORS, CASES
from sphere import read, write, solve

name='WALLABY J125956-192430'
def rows(table):
    return [r for r in read(table) if r['name']==name]

def subdivide(stars,beam):
    # Interpolate enclosed light in area within the first eight annuli.
    # Keep the last annulus unchanged so the stellar taper is identical.
    edges=np.array([0.]+[float(row['outer_arcsec']) for row in stars])/beam
    np.testing.assert_allclose(edges,np.arange(len(stars)+1))
    val=np.array([float(row['sigma_star_p50']) for row in stars])
    lum=np.r_[0.,np.cumsum(val*np.diff(edges**2))]
    p=PchipInterpolator(edges**2,lum)
    sub=[]
    for i,row in enumerate(stars[:-1]):
        x=np.linspace(edges[i],edges[i+1],9)
        areas=np.diff(x*x)
        sig=np.diff(p(x*x))/areas
        assert sig.min()>0
        np.testing.assert_allclose(sig@areas,val[i]*(2*i+1),rtol=1e-12)
        sub.extend(dict(row,inner_arcsec=l*beam,outer_arcsec=h*beam,sigma_star_p50=z)
                   for l,h,z in zip(x[:-1],x[1:],sig,strict=True))
    return sub+[stars[-1]]

def main():
    source,=rows('targets')
    beam=float(source['beam_major_arcsec'])
    assert int(source['full_stellar_annuli'])==5
    variants=rows('fits')
    assert len(variants)==7 and all(int(f['supported_crossing']) for f in variants)
    assert min(float(f['observed_radius_max_arcsec']) for f in variants)>11*beam
    prior_sets={}
    for prior in PRIORS:
        stars=sorted([r for r in rows('stars') if r['prior']==prior and r['template_lines']=='1'],
                     key=lambda r:float(r['inner_arcsec']))
        assert len(stars)==9
        prior_sets[prior]=(stars,subdivide(stars,beam))
    full,details=[],[]
    radii=np.arange(5)+.5
    cases=[('nominal',CASES[0],False,False),('thick',CASES[3],False,False),
           ('gas9',CASES[0],True,False),('stellar',CASES[0],False,True),
           ('both',CASES[0],True,True)]
    for fit in variants:
        gas=fit['variant']
        hi=[dict(r,variant='nominal') for r in rows('gas') if r['variant']==gas]
        assert max(float(r['radius_arcsec']) for r in hi)>11*beam
        for case,par,extend,smooth in cases:
            src=dict(source,supported_radius_arcsec=9*beam) if extend else source
            for prior in PRIORS:
                stars=prior_sets[prior][int(smooth)]
                found=forces(stars,hi,src,prior,par,int(os.environ['SLURM_CPUS_PER_TASK']))
                assert len(found)==5
                key=dict(gas=gas,case=case,prior=prior)
                acc=['g_baryon_m_s2','g_qumond_m_s2']
                b,q=np.array([[r[k] for k in acc] for r in found]).T*1.e10
                assert np.isfinite([b,q]).all()
                if gas=='nominal' and case in ('nominal','thick'):
                    orig=[r for r in rows('reference') if int(r['full_nmesh'])==256 and
                          r['prior']==prior and float(r['star_height_beams'])==par[2]]
                    np.testing.assert_allclose(np.array([[float(r[k]) for k in acc] for r in orig]).T*1.e10,
                                               [b,q],rtol=1.e-8,atol=1.e-12)
                full.extend(dict(**r,gas=gas,case=case) for r in found)
                summary=dict(**key,noninward=' '.join(str(i+1) for i in np.flatnonzero(q<=0)),
                             gextra4_over_r4=(q[3]-b[3])/3.5e10,gextra5_over_r5=(q[4]-b[4])/4.5e10)
                for j in (2,3):
                    ok=np.all(q[j:]>0)
                    for flag,label in [(True,'declining'),(False,'nonnegative')]:
                        value,rule,idx=solve(radii[j:],b[j:],q[j:],flag,True)[:3] if ok else ('','unsupported','')
                        summary[f'{label}_from{j+1}']=value
                        summary[f'rule_{label}_{j+1}']=rule
                details.append(summary)
                print(key,summary['declining_from4'],flush=True)
    assert len(details)==70
    write('predicted',full)
    write('sensitivity',details)
    report=[]
    for key in ['gas','case','prior']:
        for item in sorted(set(r[key] for r in details)):
            block=[r for r in details if r[key]==item]
            use=[r['declining_from4'] for r in block if r['declining_from4']!='']
            report.append(dict(axis=key,value=item,cases=len(block),valid=len(use),exact=use.count(0.),
                               smallest=min(use,default=''),largest=max(use,default=''),
                               inner_both_outward=sum(r['noninward']=='1 2' for r in block),
                               increase=sum(r['gextra5_over_r5']>r['gextra4_over_r4'] for r in block)))
    write('summary',report)

if __name__=='__main__':
    main()
