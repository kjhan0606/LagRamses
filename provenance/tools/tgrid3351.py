"""Blind mesh, domain and displaced spherical halo checks for NGC 3351."""
import sys
from pathlib import Path
import numpy as np
from ngc2403_external_halo import dm_v2, halo_structure, M_PER_KPC
from vla_angst_metadata import read_csv, write_csv

assert __debug__
geom, = [a for a in read_csv(Path('provenance/results/things_meta_1764128/geometry.csv'))
         if a['object']=='NGC3351']
phi = np.arange(360)*np.pi/180
incl = np.sqrt(((1-float(geom['ellip1_25p5']))**2-.04)/.96)
sky = float(geom['pa1_25p5'])+np.rad2deg(np.arctan2(incl*np.sin(phi), np.cos(phi)))
masks = {pa: np.floor(np.round(((sky-pa+180)%360-180)/15+.5,10))==0 for pa in (15.,22.5)}


def odd(a):
    h = (a-np.roll(a,180,axis=-1))/2
    return h[...,1,:]-.5*(h[...,0,:]+h[...,2,:])


def rms(x):
    return np.sqrt(np.mean(x*x,axis=-1))


def offsets(r,m,c):
    # 25 pc Cartesian grid over a disk of radius 1 kpc in the disc plane.
    x,y = np.mgrid[-40:41,-40:41]
    ok = x*x+y*y<=1600
    x,y = x[ok]*.025,y[ok]*.025
    r200,cc = halo_structure(m,0.)
    np.testing.assert_allclose(cc,c)
    bank = []
    for i in range(0,len(x),128):
        u,v = (a[i:i+128,None,None] for a in (x,y))
        proj = r[None,:,None]-u*np.cos(phi)-v*np.sin(phi)
        perp = u*np.sin(phi)-v*np.cos(phi)
        d = np.hypot(proj,perp)
        radial = dm_v2(d,m,r200,c)*proj/d**2*1e16/M_PER_KPC
        bank.append(odd(radial))
    result = np.concatenate(bank)
    np.testing.assert_allclose(result[(x==0)&(y==0)],0.,atol=1e-13)
    return x,y,result


rows,changes,tests = [],[],[]
cache,ref = {},{}
for path,(mode,n,dx) in zip(map(Path,sys.argv[1:]),[('base',320,4),('wide',480,4),('fine',640,2)]):
    bends = read_csv(path/'bends.csv')
    rings = read_csv(path/'rings.csv')
    assert len(rings)==18 and len(bends)==12
    if mode=='base':
        ledger = (path/'sources.csv').read_bytes()
    assert ledger==(path/'sources.csv').read_bytes()
    data = np.load(path/'forces.npz',allow_pickle=False)
    for kind in ('none','broad','strict'):
        for ml in (.5,.7):
            key = f'{kind}_{ml}'
            b,q,h = data[key]
            assert b.shape==q.shape==h.shape==(3,360)
            pick = lambda a: a['kind']==kind and float(a['ml'])==ml
            rr = [a for a in rings if pick(a)]
            assert [int(a['arcsec']) for a in rr]==[40,72,104]
            r = np.array([float(a['kpc']) for a in rr])
            m,c = float(rr[0]['m200']),float(rr[0]['c'])
            halo = dm_v2(r,m,halo_structure(m,0.)[0],c)*1e16/(M_PER_KPC*r)
            np.testing.assert_allclose(h,b+halo[:,None],rtol=1e-11)
            speeds = np.sqrt(np.mean([b,q,h],axis=2)*r*M_PER_KPC*1e-16)
            np.testing.assert_allclose(speeds,[[float(a[k]) for a in rr] for k in ('vbar','vq','vh')])
            target = odd(q-h)
            np.testing.assert_allclose(odd(h),odd(b),atol=1e-12)
            if mode=='base':
                ref[key] = speeds,target
            v0,t0 = ref[key]
            meta = dict(mode=mode,kind=kind,ml=ml)
            for pa,mask in masks.items():
                a, = [z for z in bends if pick(z) and float(z['pa'])==pa]
                assert (a['mode'],int(a['n']),int(a['dx']))==(mode,n,dx)
                raw = abs(np.log10(b[:,mask]/np.roll(b,180,axis=1)[:,mask])).max()
                diff = target[mask].mean()
                np.testing.assert_allclose([raw,diff],[float(a[k]) for k in ('raw_dex','diff')],atol=1e-12)
                central = float(a['central_dex'])
                rows.append(dict(**meta,pa=pa,raw=raw,central=central,both=int(max(raw,central)<=.05),
                                 diff=diff,change=diff-t0[mask].mean(),fraction=diff/t0[mask].mean()-1))
            changes.append(dict(**meta,max_dvq=abs(speeds[1]-v0[1]).max(),max_dvh=abs(speeds[2]-v0[2]).max(),
                                rms_signal=rms(target),relative_change=rms(target-t0)/rms(t0)))
            if mode!='fine':
                continue
            k = (m,c,*r)
            if k not in cache:
                cache[k] = offsets(r,m,c)
            x,y,bank = cache[k]
            dipole = np.stack([np.cos(phi),np.sin(phi)])
            m1 = target@dipole.T@dipole/180
            mask = masks[15.]
            local = (bank[:,mask].mean(axis=1)-target[mask].mean())
            full = rms(bank-target)/rms(target)
            for cap in (.1,.25,.5,1.):
                ok = np.hypot(x,y)<=cap+1e-10
                for label,loss in [('sector',abs(local)),('full',full)]:
                    j = np.argmin(np.where(ok,loss,np.inf))
                    tests.append(dict(**meta,cap=cap,fit=label,x=x[j],y=y[j],norm=np.hypot(x[j],y[j]),
                                      target=target[mask].mean(),local_error=local[j],relative_rms=full[j],
                                      dipole_power=(rms(m1)/rms(target))**2))
assert (len(rows),len(changes),len(tests))==(36,18,48)
for name,table in [('pairs',rows),('changes',changes),('offsets',tests)]:
    write_csv(Path(name+'.csv'),table)
