"""Check actual S4G coverage without filling gaps or using velocities."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from lvhis_na import read,save,position,WCS

root = Path(sys.argv[1])
prior = 'provenance/results/hgphot_1762155/'
sectors,cases,summary = [],[],[]
for obj in read('provenance/results/hgphot_inputs/phot.csv'):
    name = obj['object']
    c = position(obj)
    im,h = fits.getdata(root/(name+'.phot.1.fits'),header=True)
    mask,m = fits.getdata(root/(name+'.1.final_mask.fits'),header=True)
    assert im.shape==mask.shape and h['BUNIT']=='MJy/sr'
    w = WCS(h).celestial
    mw = WCS(m).celestial
    if sys.argv[2:]==['tan']:
        assert w.sip is not None and mw.sip is not None
        w.sip = mw.sip = None
    np.testing.assert_allclose(w.proj_plane_pixel_area().value*3600**2,.75**2,rtol=.005)
    cx,cy = w.world_to_pixel(c)
    grid = np.linspace(-195,195,9)
    p = w.pixel_to_world(cx+grid[:,None],cy+grid)
    err = p.separation(mw.pixel_to_world(cx+grid[:,None],cy+grid)).arcsec.max()
    assert err<.01
    y,x = np.indices(im.shape)
    use = (x-cx)**2+(y-cy)**2<340**2
    sky = w.pixel_to_world(x[use],y[use]).transform_to(c.skyoffset_frame())
    X,Y = sky.lon.arcsec,sky.lat.arcsec
    r = np.hypot(X,Y)
    z = im[use].astype(float)
    good = np.isfinite(z)&(mask[use]==0)
    bg = good&(r>190)&(r<235)
    ang = np.arctan2(Y,X)
    skybins = [z[bg&(np.floor((ang+np.pi)*6/np.pi)==k)] for k in range(12)]
    counts = np.array(list(map(len,skybins)))
    paired = (counts>100)&(np.roll(counts,6)>100)
    print(name,counts,paired.sum(),flush=True)
    assert paired.sum()>=6
    med = np.array([np.median(v) for v,ok in zip(skybins,paired) if ok])
    level = np.median(med)
    row = dict(name=name,wcs_error_arcsec=err,core_good=good[r<4].mean(),
               sky=level,sky_range=np.ptp(med),sky_n=' '.join(map(str,counts)),sky_pairs=paired.sum()//2)
    for radius in (8,16,32):
        take = good&(r<radius)
        weights = np.maximum(z[take]-level,0)
        dx,dy = np.average([X[take],Y[take]],axis=1,weights=weights)
        row.update({f'east{radius}':dx,f'north{radius}':dy,f'offset{radius}':np.hypot(dx,dy)})
    summary.append(row)
    for case in read(prior+'cases.csv'):
        if case['name']!=name:
            continue
        spec, = [a for a in read(prior+'summary.csv') if a['name']==name and a['thick']==case['thick']]
        t = np.deg2rad(float(case['pa']))
        a = X*np.sin(t)+Y*np.cos(t)
        b = (X*np.cos(t)-Y*np.sin(t))/float(case['q'])
        rho = np.hypot(a,b)
        idx = np.rint(np.arctan2(b,a)*32/np.pi).astype(int)%64
        for mid in map(int,spec['within'].split()):
            meta = dict(name=name,key=case['key'],thick=case['thick'],mid=mid)
            start = len(sectors)
            for radius in (mid-32,mid,mid+32):
                ring = np.abs(rho-radius)<4
                bins = idx[ring]
                vals = z[ring]-level
                valid = good[ring]
                for side in (0,1):
                    for k in range(-5,6):
                        select = bins==(32*side+k)%64
                        assert select.any()
                        data = vals[select&valid]
                        sectors.append(dict(**meta,radius=radius,side=side,k=k,n=int(select.sum()),
                                            valid=len(data),frac=len(data)/select.sum(),
                                            signal=np.median(data) if len(data) else np.nan))
            block = sectors[start:]
            frac = np.array([s['frac'] for s in block])
            cases.append(dict(**meta,minimum=frac.min(),mean=frac.mean(),empty=sum(frac==0),
                              half=sum(frac<.5),below_sky=sum(s['signal']<=0 for s in block)))
assert len(cases)==40 and len(sectors)==2640
save('summary.csv',summary)
save('cases.csv',cases)
save('sectors.csv',sectors)
