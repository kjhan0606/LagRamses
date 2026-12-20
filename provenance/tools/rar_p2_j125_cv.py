"""Use integrated emission on opposite sides of J125956 to test radial smoothing choices."""
import sys
import os
import numpy as np
from pathlib import Path
from scipy.optimize import nnls

sys.path.insert(0,'.')
from sphere import read, write, solve
from rar_paper2_wallaby_force import solve as fields, CASES, PRIORS
from rar_paper2_wallaby_hi_radial import (read_maps, design, fit_profile, CHANNEL_HZ, SIGMA_COEFF,
                                        threshold_crossing)

name='WALLABY J125956-192430'
def rows(file):
    return [r for r in read(file) if r['name']==name]

def main():
    src,=rows('targets')
    moment,=rows('mom')
    count,=rows('chan')
    meta,=[r for r in rows('meta') if r['team_release']==src['team_release']]
    geo,=[r for r in rows('geometry') if r['variant']=='r_outer']
    assert moment['file'].endswith('_mom0.fits') and count['file'].endswith('_chan.fits')
    assert moment['id']==meta['id'] and moment['plane']==count['plane']
    data=read_maps(src,{name:moment},{name:count},Path(moment['map_dir']),Path('channel_count'))
    prep=design(src,data,geo)
    nodes,M,D,radius,axis=prep
    beam=float(src["beam_major_arcsec"])
    assert np.isclose(beam,data['beam_major'])
    ok=data["valid"]
    scale=float(meta['f_sum_corr'])/float(meta['f_sum'])
    factor=SIGMA_COEFF*(1+float(src['redshift']))**4/data['beam_area']*scale
    obs=data['image'][ok]*factor
    sigma=float(meta['rms'])*CHANNEL_HZ*np.sqrt(data['count'][ok])*factor
    assert obs.size==4246 and sigma.min()>0
    pixels=data['pixel_area']/data['beam_area']
    weights=np.sqrt(pixels)/sigma
    x=data['east'][ok]-float(geo["east_arcsec"])
    y=data['north'][ok]-float(geo["north_arcsec"])
    phi=np.deg2rad(float(geo['pa_deg']))
    u=x*np.sin(phi)+y*np.cos(phi)
    v=x*np.cos(phi)-y*np.sin(phi)
    r=radius[ok]/beam
    np.testing.assert_allclose(np.hypot(u,v/axis)/beam,r)
    history,train,force=[],[],[]
    ref={.3:'weaker_smoothing',1.:'nominal',3.:'stronger_smoothing'}
    r45=np.array([3.5,4.5])
    strengths=(.3,1.,3.,5.,7.,10.,15.,20.,30.,40.,60.,100.,150.,200.,300.,500.,1000.)
    for strength in strengths:
        fit,profile=fit_profile(src,data,meta,meta,geo,prep,True,strength,'nominal')
        yfull=np.array([float(t['sigma_hi_msun_pc2']) for t in profile])
        if strength in ref:
            old=[float(t['sigma_hi_msun_pc2']) for t in rows('gas') if t['variant']==ref[strength]]
            np.testing.assert_allclose(yfull,old,rtol=1e-7,atol=1e-8)
        subsets={'full':np.ones(len(r),bool)}
        for key,coord in (('major',u),('minor',v)):
            for sign in (-1,1):
                label=key+('+' if sign>0 else '-')
                subsets[label]=sign*coord>beam/2
        for label,select in subsets.items():
            val=select if label=='full' else subsets[label[:-1]+('+' if label[-1]=='-' else '-')]
            if label!='full':
                assert not np.any(select & val)
            # Normalize the roughness penalty to the fraction of fitted pixels.
            lam=strength*np.sqrt(select.mean())/np.median(sigma)
            mat=np.vstack((M[select]*weights[select,None],lam*D))
            rhs=np.r_[obs[select]*weights[select],np.zeros(len(D))]
            coeff,_=nnls(mat,rhs,maxiter=10*M.shape[1])
            if label=='full':
                np.testing.assert_allclose(coeff,yfull[:-1],rtol=1e-7,atol=1e-8)
            trial=[dict(row,sigma_hi_msun_pc2=d) for row,d in zip(profile,np.r_[coeff,0.],strict=True)]
            resid=(M@coeff-obs)/sigma
            band=val & (r>=3) & (r<5)
            assert band.sum()>10
            def wrms(test):
                return np.sqrt(np.mean(resid[test]**2))
            key=dict(strength=strength,training=label)
            score=dict(**key,nfit=select.sum(),ntest=val.sum(),npair=band.sum(),
                       nominal_beam_areas_pair=band.sum()*pixels,rms_fit=wrms(select),
                       rms_test=wrms(val),rms_test_pair=wrms(band),
                       sigma_hi4=coeff[7],sigma_hi5=coeff[9])
            if label=='full':
                np.testing.assert_allclose(score['rms_fit'],fit['weighted_rms_sigma'])
            support=threshold_crossing(nodes,np.r_[coeff,0.],radius,ok,axis,data)
            score.update(diameter_beams=support['diameter_beams'],coverage=support['coverage_at_crossing'],
                         full_mask_support5=int(support['supported_crossing'] and support['diameter_beams']>=10))
            train.append(score)
            for prior in PRIORS:
                out=fields(rows('stars'),trial,src,prior,CASES[0],int(os.environ['SLURM_CPUS_PER_TASK']))
                force.extend(dict(**t,**key) for t in out)
                b,q=np.asarray([[t['g_baryon_m_s2'],t['g_qumond_m_s2']] for t in out]).T*1e10
                if label=='full' and strength in ref:
                    old=[t for t in read('baseline') if t['case']=='nominal' and
                         t['gas']==ref[strength] and t['prior']==prior]
                    np.testing.assert_allclose(q,[float(t['g_qumond_m_s2'])*1e10 for t in old],rtol=1e-7,atol=1e-10)
                gap=np.diff((q[3:]-b[3:])/r45).item()*1e-10
                limit=solve(r45,b[3:],q[3:],True,True)[0] if min(q[3:])>0 else ''
                outer=solve(np.array([2.5,3.5,4.5]),b[2:],q[2:],True,True)[0] if min(q[2:])>0 else ''
                all5=solve(np.arange(5)+.5,b,q,True,True)[0] if min(q)>0 else ''
                history.append(dict(**key,prior=prior,gap_per_beam=gap,min_speed_fraction=limit,
                                    outer_three=outer,all_five=all5,
                                    noninward=' '.join(str(i+1) for i in np.flatnonzero(q<=0))))
        print(strength,flush=True)
    assert len(force)==50*len(strengths) and len(history)==10*len(strengths) and len(train)==5*len(strengths)
    write('cross',train)
    write('fields',force)
    write('pairs',history)
    table=[]
    for strength in sorted(set(row['strength'] for row in train)):
        block=[row for row in train if row['strength']==strength]
        folds=[row for row in block if row['training']!='full']
        pred=[row for row in history if row['strength']==strength]
        full=[row for row in pred if row['training']=='full']
        half=[row for row in pred if row['training']!='full']
        table.append(dict(strength=strength,full_rms=block[0]['rms_fit'],
                          mean_heldout_rms=np.mean([row['rms_test'] for row in folds]),
                          mean_heldout_rms_pair=np.mean([row['rms_test_pair'] for row in folds]),
                          full_support5=block[0]["full_mask_support5"],full_constant=full[0]['min_speed_fraction'],full_formed=full[1]['min_speed_fraction'],
                          triple_constant=full[0]['outer_three'],triple_formed=full[1]['outer_three'],
                          five_constant=full[0]['all_five'],five_formed=full[1]['all_five'],
                          positive_half=sum(row['gap_per_beam']>0 for row in half),
                          half_with_circular_pair=sum(row['min_speed_fraction']!='' for row in half),
                          half_exact=sum(row['min_speed_fraction']==0 for row in half)))
    for row,original in zip(table,read('prior_run')):
        for k,v in original.items():
            np.testing.assert_allclose(float(row[k]),float(v),atol=1e-10,rtol=1e-8)
    write('summary',table)

if __name__=='__main__':
    main()
