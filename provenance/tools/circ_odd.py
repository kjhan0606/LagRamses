"""Restore sector light in the Circinus radial window with fixed ring totals."""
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
    trials,patterns = [],{16:[],32:[]}
    labels = []
    radial = np.arange(4,1448,8)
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
        xx = e*np.sin(pa)+n*np.cos(pa)
        yy = (e*np.cos(pa)-n*np.sin(pa))/np.cos(inc)
        ang = (np.arctan2(yy[inside],xx[inside])[order]%(2*np.pi))/(2*np.pi)
        partition = {}
        for nb in patterns:
            code = b[order]*nb+np.floor(ang*nb).astype(int)%nb
            partition[nb] = np.argsort(code),np.bincount(code,minlength=len(radial)*nb)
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
                for nb,(perm,size) in partition.items():
                    sectors = np.split(pix[perm],size.cumsum()[:-1])
                    B = np.array([np.median(v) if v.size else 0 for v in sectors]).reshape(-1,nb).clip(min=0)
                    use = (size.reshape(-1,nb).min(1)>=5)&(B.sum(1)>0)
                    B[~use] = 1.
                    B /= B.mean(1,keepdims=True)
                    mass = weights[:,None]*B
                    np.testing.assert_allclose(mass.mean(1),weights,atol=1e-12)
                    patterns[nb].append(mass)
                labels.append((k,model,method))
    save('light.csv',summary)
    assert len(labels)==64
    assert Path('light.csv').read_bytes()==(src/'circ_sky_1761614/light.csv').read_bytes()
    chosen = np.flatnonzero((mids>=392)&(mids<=648))
    np.testing.assert_array_equal(mids[chosen],np.arange(392,649,16))
    rr = mids[chosen,None]+np.array([-192,0,192])
    radii = np.unique(rr)
    loc = np.searchsorted(radii,rr)
    unit = 6.67430e-11*1.98847e30/(3.085677581491367e16**2)*1e19/(1e6*np.deg2rad(1/3600))**2
    S = 2048
    theta = (np.arange(S)+.5)*2*np.pi/S
    x = radial[:,None]*np.cos(theta)
    y = radial[:,None]*np.sin(theta)
    fields = dict(r=rr)
    for eps in kernels:
        centre = -x/(radial[:,None]**2+eps**2)**1.5
        mat = []
        for rad in radii:
            dx = rad-x
            h = (dx/(dx**2+y**2+eps**2)**1.5-centre)*unit/S
            # Rotate source azimuth relative to the test ray. Subtract the
            # central field projected on that same ray before integration.
            for index in list(range(-5,6))+list(range(27,38)):
                mat.append(np.roll(h,index*(S//64),axis=1).reshape(len(radial),32,-1).sum(2))
        mat = np.stack(mat)
        control = mat.sum(2).reshape(len(radii),22,-1)[loc]
        np.testing.assert_allclose(control,np.broadcast_to(kernels[eps][chosen,:,None,:],control.shape),
                                   rtol=1e-9,atol=1e-10)
        for nb in patterns:
            A = mat.reshape(len(mat),len(radial),nb,-1).sum(3).reshape(len(mat),-1)
            full = np.stack(patterns[nb])
            even = (full+np.roll(full,nb//2,axis=2))/2
            outer = full.copy()
            outer[:,radial<64] = even[:,radial<64]
            for mode,mass in [('even',even),('full',full),('outer',outer)]:
                values = (mass.reshape(len(labels),-1)@A.T).reshape(len(labels),len(radii),2,11)
                if mode=='even':
                    np.testing.assert_allclose(values[:,:,0],values[:,:,1],rtol=1e-9,atol=1e-10)
                fields[f's{eps}_{nb}_{mode}'] = values
                for (k,model,method),star in zip(labels,values,strict=True):
                    for ml in (.5,.7):
                        g = gas[eps,k][chosen]+ml*star[loc]
                        with np.errstate(invalid='ignore',divide='ignore'):
                            score = np.max(abs(np.log10(g[:,:,0]/g[:,:,1])),axis=(1,2))
                        score[g.min(axis=(1,2,3))<=0] = np.inf
                        assert not np.isnan(score).any()
                        trials.append(dict(origin=k,sky=model,method=method,eps=eps,ml=ml,
                          bins=nb,mode=mode,best=score.min(),passed=int((score<=.05).sum()),
                          mids=' '.join(map(str,mids[chosen][score<=.05]))))
    groups = []
    for nb in patterns:
        for mode in ('even','full','outer'):
            t = [v for v in trials if v['bins']==nb and v['mode']==mode]
            assert len(t)==256
            common = set.intersection(*(set(v['mids'].split()) for v in t))
            groups.append(dict(bins=nb,mode=mode,any_pass=sum(v['passed']>0 for v in t),
                               best=min(v['best'] for v in t),common=len(common),
                               mids=' '.join(sorted(common))))
    save('summary.csv',groups)
    save('trials.csv',trials)
    np.savez_compressed('fields.npz',labels=np.array(labels),**fields)
