"""Compare two observed tracers on identical NGC 7793 rings without fitting a halo."""
import json,csv
from pathlib import Path
import numpy as np
from ngc2403_external_halo import dm_v2
from ngc2403_cpu512_radial_holdout import M_PER_KPC,sha256
from ngc7793_outer_holdout import read_inputs

ref=json.loads(Path('reference.json').read_text())
r,arc,b,q,data,cross,hashes=read_inputs(Path('src'))
assert ref['force_source_stellar_mass_to_light']==.5
assert all(ref['inputs_sha256'][k]==v for k,v in hashes.items())
paired={d['radius_arcsec']:d for d in cross['halpha_and_hi_at_common_angular_radii']}
ix=np.flatnonzero(np.isin(arc,list(paired)))
assert len(ix)==11
obs={t:np.array([paired[arc[i]][t+'_velocity_km_s'] for i in ix]) for t in ('halpha','hi')}
np.testing.assert_allclose(obs['hi']-obs['halpha'],[paired[arc[i]]['hi_minus_halpha_km_s'] for i in ix])
x=np.genfromtxt('src/compiled_resolution_radii.csv',delimiter=',',names=True)
np.testing.assert_array_equal(x['radius_kpc'],r)
profiles={}
for mesh in (256,512):
    g=x[f'gbar_{mesh}_m_s2']
    assert np.all(g>0)
    ga=.5*(g+np.sqrt(g*g+4*1.2e-10*g))
    np.testing.assert_allclose(ga**2/(ga+1.2e-10),g,atol=0,rtol=1e-12)
    factor=r*M_PER_KPC/1e6
    A=np.sqrt(ga*factor)
    Q=x[f'vqumond_{mesh}_km_s']
    np.testing.assert_allclose(Q**2,x[f'gqumond_{mesh}_m_s2']*factor,rtol=1e-10)
    if mesh==512:
        np.testing.assert_allclose(g*factor,b,rtol=1e-12)
        np.testing.assert_allclose(Q,q,rtol=1e-12)
    profiles[mesh]=(g*factor,Q,A)
delta=[Q-A for B,Q,A in profiles.values()]
print('25 rings Q-A min max and maximum mesh shift',min(delta[1]),max(delta[1]),max(abs(delta[0]-delta[1])))
j=np.searchsorted(r,ref['outer_force_radii_kpc'])
np.testing.assert_array_equal(r[j],ref['outer_force_radii_kpc'])
rows=[]
def rms(x):
    return np.sqrt(np.mean(x*x))
for subset,sel in [('all',arc[ix]>0),('outer',arc[ix]>=240)]:
    i=ix[sel]
    assert len(i)==(11 if subset=='all' else 5)
    X=np.column_stack([np.ones(len(i)),np.log10(r[i])])
    def shape(v):
        y=2*np.log10(v)-np.log10(r[i])
        z=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
        np.testing.assert_allclose(z@X,0,atol=1e-12)
        return z
    h,t=obs['halpha'][sel],obs['hi'][sel]
    for mesh,(B,Q,A) in profiles.items():
        print(subset,mesh,'tracer rms, Q-A rms',rms(t-h),rms(Q[i]-A[i]),'shape dex',rms(shape(t)-shape(h)),rms(shape(Q[i])-shape(A[i])))
        models=[('algebraic',0.,0.,A)]
        for anchor,group in ref['nfw_plus_baryons'].items():
            for m in group:
                N=np.sqrt(B+dm_v2(r,m['dmo_m200c_msun'],m['r200c_kpc'],m['c200c']))
                if mesh==512:
                    np.testing.assert_allclose(N[j],m['speed_km_s'],rtol=1e-12)
                models.append((anchor,m['stellar_offset_dex'],m['concentration_offset_dex'],N))
        assert len(models)==19
        for metric,fun in [('kms',lambda z:z),('shape_dex',shape)]:
            u,v=fun(h),fun(t)
            f=fun(Q[i])
            counts=np.zeros(3,int)
            for anchor,s,c,M in models:
                g=fun(M[i])
                scores=[rms(p-z) for z in (u,v) for p in (f,g)]
                a,b0,d,e=scores
                np.testing.assert_allclose((d*d-e*e)-(a*a-b0*b0),2*np.mean((v-u)*(g-f)),rtol=1e-9,atol=1e-14)
                if anchor!='algebraic':
                    counts+=np.array([a<b0,d<e,(a-b0)*(d-e)<0],int)
                rows.append([subset,mesh,metric,anchor,s,c,*scores])
            print(metric,'lower Q rms Halpha HI, reversed',*counts,'Q and A rms by tracer',*rows[-19][6:])
with open('scores.csv','x') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('sample mesh metric comparison ds dc halpha_q halpha_other hi_q hi_other'.split())
    w.writerows(rows)
with open('shared.csv','x') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('arcsec kpc halpha hi q256 a256 q512 a512'.split())
    w.writerows(zip(arc[ix],r[ix],*obs.values(),*[z[ix] for vals in profiles.values() for z in vals[1:]],strict=True))
