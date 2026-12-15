"""Paired force residuals with the halo held fixed across gas map choices."""
import csv
import sys
from pathlib import Path
import numpy as np
from ddo133_velocity import grid,FACT
from ddo133_age import DI
from ddo133_quadrupole import A,KPC,modes,basis,fit
from ddo133_discaxis import save

base,src,out=map(Path,sys.argv[1:])
out.mkdir()
r=A*KPC
sel=np.isin(A,np.arange(110,166,11))
D=-.5*np.diff(np.eye(6),n=2,axis=0)
np.testing.assert_allclose(D@np.stack([np.ones(6),A[sel]],axis=1),0)
with open('provenance/results/ddo133_bendcov_1757093/products/contrast.csv') as f:
    previous={(int(x['view']),x['stat'],x['component']):float(x['residual_rms'])
              for x in csv.DictReader(f) if x['level']=='13'}
rows=[]; rings=[]; bends=[]
labels=('robust','smoothed','normalized','natural')


def load_fields(z,prefix):
    values=[]
    for k in ('g','q'):
        v,m=modes(z[prefix+k+'_plane'])
        assert np.isfinite(v).all() and np.all(v[sel]>0)
        # Independent 256-ray monopoles saved by the original field solver.
        ref=z[prefix+k+'_mean'][1,DI]*FACT
        assert np.max(abs(v[sel]/ref[sel]-1))<.005
        values.append((v,m[2]))
    return values


def rms(a):
    return np.sqrt(np.mean(abs(a)**2))


for origin,task,view in [('p3',5,0),('iorio',7,9)]:
    fields={}
    with np.load(base/f'ddo133_mass_1753409_{task}/products/planes.npz') as z:
        assert z['origin']==origin and z['pa']==20 and z['ml']==.3
        laws,h=grid(float(z['extended_mass']),.3,'assigned')
        for label in ('robust','natural'):
            fields[label]=load_fields(z,f'extended_{label}_fine_')
    for label in ('smoothed','normalized'):
        with np.load(src/f'{origin}_{label}.npz') as z:
            fields[label]=load_fields(z,'')
    (g0,N0),(q0,F0)=fields['robust']
    den=np.diff(np.r_[0,(q0-g0)*r*r])/np.diff(np.r_[0,r**3])
    assert min(den)>0
    B=basis(r,den,4)
    fixed=B@fit(B,F0-N0)
    metrics={}
    for label in labels:
        (g,N),(q,F)=fields[label]
        speeds={}
        for law in ('nfw','dc14'):
            acc=g+h[laws.index((law,0.,0.)),DI]/r
            speeds[law]=np.sqrt(acc[sel]*r[sel])
            metrics.setdefault(law,{})[label]=np.log10(q[sel]/acc[sel])
        for j,component in enumerate(('radial','tangential')):
            for model,delta in [('sphere',0.),('four',fixed)]:
                gap=F-N-delta
                metrics.setdefault(model+'_'+component,{})[label]=gap[j,sel]/q0[sel]
        for i,a in enumerate(A[sel]):
            rings.append(dict(origin=origin,map=label,arcsec=a,kpc=r[sel][i],gbar_ms2=g[sel][i]/FACT,
                              q_ms2=q[sel][i]/FACT,q_kms=np.sqrt(q[sel][i]*r[sel][i]),
                              nfw_kms=speeds['nfw'][i],dc14_kms=speeds['dc14'][i]))
    for key,curves in metrics.items():
        for stat,T in [('raw',np.eye(6)),('bend',D)]:
            y=np.stack([T@curves[label] for label in labels])
            if key.startswith('four_'):
                np.testing.assert_allclose(rms(y[0]),previous[view,stat,key[5:]],rtol=1e-7,atol=1e-12)
            shifts=np.diff(y,axis=0)
            np.testing.assert_allclose(shifts.sum(0),y[-1]-y[0],atol=1e-12)
            if stat=='bend':
                for i,a in enumerate(A[sel][1:-1]):
                    for label,v in zip(labels,y[:,i],strict=True):
                        bends.append(dict(origin=origin,metric=key,arcsec=a,map=label,real=v.real,imag=v.imag))
            row=dict(origin=origin,metric=key,stat=stat,robust=rms(y[0]),natural=rms(y[-1]),
                     beam=rms(shifts[0]),mass=rms(shifts[1]),structure=rms(shifts[2]),
                     total=rms(y[-1]-y[0]),ratio=rms(y[-1]-y[0])/rms(y[0]),
                     structure_ratio=rms(shifts[2])/rms(y[0]),
                     cosine=np.vdot(y[0],y[-1]).real/(np.linalg.norm(y[0])*np.linalg.norm(y[-1])))
            rows.append(row)
            if stat=='bend':
                print(origin,key,*[round(v,6) for v in list(row.values())[3:]],flush=True)
assert len(rows)==24 and len(rings)==48 and len(bends)==192
save(out/'summary.csv',rows)
save(out/'rings.csv',rings)
save(out/'bends.csv',bends)
