"""Sensitivity of W1 radial light profiles to sky level and compact bright structure."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from lvhis_na import read,save,position

root = Path(sys.argv[1])
src = Path('provenance/results')
lv = {int(r['id']):r for r in read(src/'lvhis_1759922/screen.csv')}
trial = read(src/'lvhis_w1_1761130/symmetry.csv')
geom = {int(r['id']):r for r in read(src/'lvhis_outer_1760979/screen.csv')}
profiles,summary,background = [],[],[]
def stats(v):
    assert len(v)>=10 and np.isfinite(v).all()
    m = np.median(v)
    sig = 1.4826*np.median(abs(v-m))
    take = abs(v-m)<=3*sig
    return np.array([v.mean(),m,v[take].mean()]), 1-take.mean()

def coords(w,o,shape):
    e,n = np.empty(shape),np.empty(shape)
    for i in range(0,len(e),128):
        y,x = np.indices(e[i:i+128].shape)
        sky = w.pixel_to_world(x,y+i).transform_to(o.skyoffset_frame())
        e[i:i+128],n[i:i+128] = sky.lon.arcsec,sky.lat.arcsec
    return e,n

for row in read(src/'lvhis_origins_1761157/common.csv'):
    num = int(row['id'])
    if num!=66:
        continue
    sets = [s for s in trial if int(s['id'])==num]
    tile, = {s['tile'] for s in sets}
    folder = 'lvhis_wide' if num in (31,66) else 'lvhis_w1'
    data,h = fits.getdata(root/folder/(tile+'.fits.gz'),header=True)
    assert h['BAND']==1 and h['COADDID']==tile and h['MAGZP']==20.5 and h['BUNIT']=='DN'
    w = WCS(h).celestial
    scale = 10**(-.4*(h['MAGZP']-3.24))
    sr = abs(np.linalg.det(w.pixel_scale_matrix))*(np.pi/180)**2
    origin = position(lv[num])
    inc,pa = np.deg2rad([float(lv[num]['inc_deg']),float(geom[num]['pa'])])
    rhi = int(lv[num]['rhi_arcsec'])
    outer = max(map(int,row['mids'].split()))+int(geom[num]['spacing'])
    east,north = coords(w,origin,data.shape)
    z = data.astype(float)
    finite = np.isfinite(z)
    radius = np.hypot(east,north)
    sky = (radius>=1.02*rhi)&(radius<1.10*rhi)&finite
    sec = np.floor(np.arctan2(north[sky],east[sky])*6/np.pi).astype(int)%12
    skyvals = z[sky]
    sizes = np.bincount(sec,minlength=12)
    assert sizes.min()>50
    skyests = np.array([stats(skyvals[sec==k])[0] for k in range(12)])
    skyzero = np.median(skyests,axis=0)
    scatter = 1.4826*np.median(abs(skyests-skyzero),axis=0)
    expected = np.pi*(1.10**2-1.02**2)*np.deg2rad(rhi/3600)**2/sr
    old = read(src/'lvhis_light_1761248/summary.csv')
    with np.load(src/'lvhis_ring_1761575/rings.npz') as f:
        kernels = {eps:f[f'k66_{eps}'] for eps in (16,32)}
        mids = f['r66'][:,1]
        gas = {(eps,k):f[f'g66_{eps}_{k}'] for eps in kernels for k in (0,12,44,80)}
    assert len(mids)==55 and outer==1448
    # Coefficients of a plane expressed in DN per H I radius.
    X = np.column_stack([np.ones(12)]+[np.bincount(sec,weights=x[sky])/sizes/rhi for x in (east,north)])
    models = {'flat':np.vstack([skyzero,np.zeros((2,3))])}
    for skip in range(-1,6):
        take = np.arange(12)%6!=skip
        C = np.linalg.lstsq(X[take],skyests[take],rcond=None)[0]
        np.testing.assert_allclose(np.linalg.lstsq(X[take],X[take],rcond=None)[0],np.eye(3),atol=1e-12)
        models['plane' if skip<0 else f'omit{skip}'] = C
    trials = []
    for model,C in models.items():
        for col,method in enumerate(('median','clipped'),1):
            resid = skyests[:,col]-X@C[:,col]
            background.append(dict(model=model,method=method,zero=C[0,col],east=C[1,col],
                                   north=C[2,col],rms=np.sqrt(np.mean(resid**2))))
    for s in [dict(lo=0,east=0,north=0)]+sets:
        k = int(s['lo'])
        e,n = east-int(s['east']),north-int(s['north'])
        r = np.hypot(e*np.sin(pa)+n*np.cos(pa),(e*np.cos(pa)-n*np.sin(pa))/np.cos(inc))
        inside = finite&(r<outer)
        b = (r[inside]//8).astype(int)
        order = np.argsort(b)
        counts = np.bincount(b)
        assert counts.min()>=10 and len(counts)==outer//8
        raw,ex,ny = (a[inside][order] for a in (z,east,north))
        prev, = [p for p in old if p['id']=='66' and int(p['origin'])==k]
        for model,C in models.items():
            for col,method in enumerate(('median','clipped'),1):
                sky0,ce,cn = C[:,col]
                pix = raw-(sky0+(ce*ex+cn*ny)/rhi)
                light = np.array([stats(v)[0][col] for v in np.split(pix,counts.cumsum()[:-1])])
                lum = light*counts*scale*100
                total = lum.sum()
                if model=='flat':
                    np.testing.assert_allclose(total,float(prev[method])/1e8,rtol=1e-8)
                pos = lum.clip(min=0)
                valid = total>0
                summary.append(dict(origin=k,model=model,method=method,total=total,
                                    negative=-lum[lum<0].sum(),valid=int(valid)))
                if not valid:
                    continue
                weights = pos*(total/pos.sum())
                np.testing.assert_allclose(weights.sum(),total)
                for eps,K in kernels.items():
                    for ml in (.5,.7):
                        g = gas[eps,k]+(K@(weights*ml))[:,:,None,None]
                        with np.errstate(invalid='ignore',divide='ignore'):
                            mismatch = np.max(abs(np.log10(g[:,:,0]/g[:,:,1])),axis=(1,2))
                        mismatch[g.min(axis=(1,2,3))<=0] = np.inf
                        assert not np.isnan(mismatch).any()
                        trials.append(dict(origin=k,model=model,method=method,eps=eps,ml=ml,
                            best=mismatch.min(),passed=int((mismatch<=.05).sum()),
                            mids=' '.join(map(str,mids[mismatch<=.05]))))
    assert len(summary)==64 and len(trials)==4*sum(v['valid'] for v in summary)
    groups = []
    for model in models:
        case = [v for v in trials if v['model']==model]
        sets1 = [set(v['mids'].split()) for v in case]
        common = set.intersection(*sets1) if len(case)==32 else set()
        ls = [v['total'] for v in summary if v['model']==model]
        groups.append(dict(model=model,lo=min(ls),hi=max(ls),valid=len(case),
                           some=sum(v['passed']>0 for v in case),
                           any_count=len(set().union(*sets1)),common=len(common),
                           common_mids=' '.join(map(str,sorted(map(int,common))))))
    save('sky.csv',background)
    save('light.csv',summary)
    save('trials.csv',trials)
    save('summary.csv',groups)
