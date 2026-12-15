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
    for k in range(12):
        background.append(dict(id=num,sector=k,pixels=sizes[k],mean=skyests[k,0],
                               median=skyests[k,1],clipped=skyests[k,2]))
    for s in [dict(east=0,north=0,lo=0)]+sets:
        e = east-int(s['east'])
        n = north-int(s['north'])
        r = np.hypot(e*np.sin(pa)+n*np.cos(pa),(e*np.cos(pa)-n*np.sin(pa))/np.cos(inc))
        inside = finite&(r<outer)
        bins = (r[inside]//8).astype(int)
        counts = np.bincount(bins)
        assert len(counts)==outer//8 and counts.min()>=10
        data1 = np.split(z[inside][np.argsort(bins)],counts.cumsum()[:-1])
        measures,removed = zip(*(stats(p) for p in data1))
        excess = np.stack(measures)-skyzero
        total = (counts@excess)*scale*1e10
        noise = counts.sum()*scatter*scale*1e10
        sigma = excess*scale*np.cos(inc)/(100*sr)
        np.testing.assert_allclose(counts@sigma*sr*1e12/np.cos(inc),total)
        for k,vals in enumerate(sigma):
            profiles.append(dict(id=num,origin=s['lo'],r_mid=8*k+4,pixels=counts[k],
                                 excluded=removed[k],mean=vals[0],median=vals[1],clipped=vals[2]))
        summary.append(dict(id=num,origin=s['lo'],outer=outer,sky_fill=len(skyvals)/expected,
                            raw=total[0],median=total[1],clipped=total[2],sky_median=noise[1],
                            sky_clipped=noise[2],excluded=counts@removed/counts.sum()))
assert len(summary)==16
save('summary.csv',summary)
save('profiles.csv',profiles)
save('sky.csv',background)
