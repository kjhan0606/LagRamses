"""Fixed-halo transfer onto WALLABY baryon maps. No observed rotation data."""
import csv
import json
from pathlib import Path

import numpy as np

G = 4.30091727003628e-6
KPC = 3.0856775814913673e19
ARCSEC = 206264.806247
PRIORS = ('constant_sfr_broad','broad_formed_mass')


def read(name):
    with open(name+'.csv') as stream:
        return list(csv.DictReader(stream))


def write(name,rows):
    with open(name+'.csv','x') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def quantiles(rows,**values):
    for key,v in values.items():
        assert np.isfinite(v).all()
        for suffix,x in zip(('16','50','84'),np.quantile(v,[.16,.50,.84]),strict=True):
            rows[key+suffix]=x


def nfw(m,c,r):
    r200 = (G*m/(100*.06736**2))**(1/3)
    x = r*c[:,None]/r200[:,None]
    def f(y):
        return np.log1p(y)-y/(1+y)
    return G*m[:,None]*(1-.0493017/.315)*f(np.minimum(x,c[:,None]))/f(c[:,None])/r


def halo_inputs():
    donors={}
    native=[]
    for run in Path('hosts.txt').read_text().splitlines():
        path=Path(run)
        host=json.loads((path/'host.json').read_text())
        name=host['run'].split('_')[0]
        assert name not in donors
        z=dict(np.load(path/'enclosed.npz',allow_pickle=False))
        r=z['radius']
        np.testing.assert_allclose(r,np.arange(1,len(r)+1)/100,rtol=0,atol=1.e-12)
        assert r[-1]==host['last_clean_kpc'] and not z['coarse_count'].any()
        for k in ('gas','star','dm'):
            assert np.all(np.diff(z[k+'_mass'])>=0) and np.all(np.diff(z[k+'_count'])>=0)
        donors[name]=(host,z)
        for x in [1.,2.,3.,5.,8.,10.,12.,15.,20.]:
            if x>r[-1]:
                continue
            j=np.searchsorted(r,x)
            assert r[j]==x
            bary=z['star_mass'][j]+z['gas_mass'][j]
            total=bary+z['dm_mass'][j]
            b=G*bary/x**2*1e6/KPC
            g=G*total/x**2*1e6/KPC
            ref=b/(-np.expm1(-np.sqrt(b/1.2e-10)))
            assert b>0 and g>b
            native.append(dict(host=name,r_kpc=x,Mstar90=host['Mstar90'],baryon_msun=bary,dm_msun=total-bary,
                               n_dm=z['dm_count'][j],n_star=z['star_count'][j],n_gas=z['gas_count'][j],
                               gbar_spherical=b,gtot_spherical=g,log_ratio=np.log10(g/ref)))
    write('native',native)
    return donors


def main():
    donors=halo_inputs()
    archive=np.load('draws.npz',allow_pickle=False)
    order=json.loads(Path('contract.json').read_text())['candidate_order']
    stellar=read('stellar')
    prior_info=read('halo')
    # Use flag-0 DR1 systems with a common distance prescription and both
    # stellar proxies between 1e8 and 10^9.5 solar masses. Separate satellites.
    maps=read('fields')
    selected={v['name']:v for v in read('summary') if v['strength']==v['chosen'] and float(v['qflag'])==0}
    targets=[n for n in order if n in selected and
             all(8<=float(v['stellar_logmass_p50'])<=9.5 for v in prior_info if v['name']==n)]
    assert set(targets)=={'WALLABY J124433-021916','WALLABY J123636+063715','WALLABY J124531-003203'}
    joint,rings=[],[]
    for name in targets:
        for prior in PRIORS:
            st,=[v for v in stellar if v['name']==name and v['prior']==prior and v['template_lines']=='1']
            row,=[v for v in prior_info if v['name']==name and v['prior']==prior]
            assert int(row['satellite'])==int(name!='WALLABY J124433-021916')
            tag='candidate'+str(order.index(name))+'_'+prior+'_'
            d=archive[tag+'distance_mpc']
            assert d.shape==(4096,) and np.all(d>0)
            stars=d**2*float(st['enclosed_stellar_mass_per_DA_Mpc2'])
            np.testing.assert_allclose(np.median(np.log10(stars)),float(row['stellar_logmass_p50']),rtol=1e-10)
            curve=[v for v in maps if v['name']==name and v['strength']==selected[name]['chosen'] and v['prior']==prior]
            assert len(curve)==3
            angle=np.array([float(v['radius_arcsec']) for v in curve])
            r=angle[None,:]/ARCSEC*d[:,None]*1e3
            np.testing.assert_allclose(r,archive[tag+'radius_kpc'],rtol=1.e-10)
            b,q=np.array([[float(v[k]) for k in ('g_baryon_m_s2','g_qumond_m_s2')] for v in curve]).T
            vq=np.sqrt(q*r*KPC/1.e6)
            vb2=b*r*KPC/1.e6
            assert np.all(vb2>0) and np.all(vq>0)
            nfw2=nfw(archive[tag+'halo_mass_msun'],archive[tag+'concentration'],r)
            assert nfw2.shape==r.shape
            for label in ['NFW',*donors]:
                key=dict(name=name,prior=prior,satellite=row['satellite'],halo=label)
                if label=='NFW':
                    dark=nfw2
                    valid=np.all((r>0)&(r<=20),axis=1)
                    delta=np.zeros(len(d))
                    counts=np.zeros_like(r)
                    spacing=np.zeros_like(r)
                    change=np.zeros_like(r)
                else:
                    host,z=donors[label]
                    radius=z['radius']
                    valid=np.all((r>=radius[0])&(r<=min(20.,radius[-1])),axis=1)
                    delta=np.log10(host['Mstar90']/stars)
                    i=np.clip(np.searchsorted(radius,r),1,len(radius)-1)
                    assert np.all(r[valid]>=radius[(i-1)[valid]]) and np.all(r[valid]<=radius[i[valid]])
                    counts=z['dm_count'][i-1]
                    spacing=r*1000/host['softening_dm_pc']
                    mass=np.interp(r,radius,z['dm_mass'])
                    dark=G*mass/r
                    # Endpoints of a 10 pc mass bin bound the interpolation uncertainty.
                    change=np.sqrt(vb2+G*z['dm_mass'][i]/r)-np.sqrt(vb2+G*z['dm_mass'][i-1]/r)
                v=np.sqrt(vb2+dark)
                for cut,mask in [('aperture',valid),('mass_window',valid & (abs(delta)<=.3))]:
                    if label=='NFW' and cut=='mass_window':
                        continue
                    record=dict(**key,selection=cut,ndraw=int(mask.sum()),mass_offset_at_median=float(np.median(delta)) if label!='NFW' else '')
                    if mask.any():
                        for j in range(3):
                            point=dict(**key,selection=cut,ring=j+1,ndraw=int(mask.sum()),angle_arcsec=angle[j])
                            quantiles(point,da=d[mask],r=r[mask,j],q=vq[mask,j],model=v[mask,j],diff=vq[mask,j]-v[mask,j])
                            point.update(n_dm_min=int(counts[mask,j].min()) if label!='NFW' else '',
                                         r_over_eps_min=spacing[mask,j].min() if label!='NFW' else '',
                                         max_bin_kms=change[mask,j].max() if label!='NFW' else '')
                            rings.append(point)
                        ratio=v[mask]/vq[mask]
                        for start in (0,1):
                            x=ratio[:,start:]
                            # Optional shape diagnostic, analytically remove one speed normalization.
                            norm=(x.max(axis=1)-x.min(axis=1))/(x.max(axis=1)+x.min(axis=1))
                            raw=np.max(abs(x-1),axis=1)
                            assert (raw>=norm-1.e-14).all()
                            quantiles(record,**{'raw'+str(start+1)+'_':raw,'shape'+str(start+1)+'_':norm})
                        record['within_5pct']=int((np.max(abs(ratio-1),axis=1)<=.05).sum())
                    joint.append(record)
    write('rings',rings)
    # Normalize keys for empty selections, preserving exclusions.
    write('joint',[{k:r.get(k,'') for k in joint[0]} for r in joint])
    assert len(joint)==6*(1+2*len(donors)) and len(rings)==3*sum(t['ndraw']>0 for t in joint)
    print('donors',list(donors),'targets',targets,'rows',len(rings))


if __name__=='__main__':
    main()
