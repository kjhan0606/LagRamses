"""Blind HI coverage and AllWISE W1 background checks for four additional discs."""
from pathlib import Path
import sys
import numpy as np
from mhongoose_centres import SAMPLE, RESULTS, coordinates, read, SkyCoord, fits, WCS, u
from eso_pair_sources import axes, positions, RAYS
from ngc1744_histories import save

TILES = {'J0008-34':['0018m349_ac51'],'J0031-22':['0081m228_ac51'],
         'J0310-39':['0483m394_ac51'],'J1106-14':['1659m152_ac51','1660m137_ac51']}
RAD = np.arange(8,249,16)


def light(file,tile,origin,rot):
    im,h = fits.getdata(file,header=True)
    assert h['BAND']==1 and h['COADDID']==tile and h['BUNIT']=='DN'
    w = WCS(h).celestial
    j,i = np.indices(im.shape)
    x,y = positions(w.pixel_to_world(i.ravel(),j.ravel()),origin,rot)
    r = np.hypot(x,y)
    sky = np.hypot(x,y/np.linalg.norm(rot[1]))
    val = im.ravel()
    which = np.floor(12*(np.arctan2(y,x)+np.pi)/(2*np.pi)).astype(int)%12
    ann = (sky>=270)&(sky<320)&np.isfinite(val)
    sizes = np.bincount(which[ann],minlength=12)
    if sizes.min()<100:
        return dict(tile=tile,min_pixels=sizes.min(),sky_dn='',scatter_dn='',inner_dn='',above='')
    bg = np.array([np.median(val[ann&(which==k)]) for k in range(12)])
    zero = np.median(bg)
    scatter = 1.4826*np.median(abs(bg-zero))
    center = (r<32)&np.isfinite(val)
    assert center.sum()>100 and scatter>0
    excess = np.median(val[center])-zero
    return dict(tile=tile,min_pixels=sizes.min(),sky_dn=zero,scatter_dn=scatter,
                inner_dn=excess,above=excess/scatter)


def main(root,out):
    out.mkdir()
    wise = root/'w1_screen'
    cat = read(wise/'s4g.csv')
    sparc = [v for v in read(RESULTS/'rar_feature_sample_20261203/centres.csv') if v['catalogue']=='SPARC']
    assert len(cat)>2000 and len(sparc)==175
    sc = SkyCoord([float(v['ra']) for v in cat],[float(v['dec']) for v in cat],unit=u.deg)
    sp = SkyCoord([float(v['ra_deg']) for v in sparc],[float(v['dec_deg']) for v in sparc],unit=u.deg)
    rings,images,summary = [],[],[]
    for row in read(SAMPLE/'geometry.csv'):
        key = row['id']
        if key not in TILES:
            continue
        assert not row['excluded_deg']
        data,h = fits.getdata(root/'astrometry'/key/'r15_t00_mom0_pb.fits',header=True)
        w = WCS(h).celestial
        assert data.ndim==2 and h['BUNIT']=='Jy/beam*m/s'
        inc,pa = float(row['inclination_deg']),float(row['pa_deg'])
        rot = axes(inc,pa)
        beam = h['BMAJ']*3600
        step = int(np.ceil(beam/np.cos(np.deg2rad(inc))/16))
        a = RAYS*2*np.pi/64
        xy = RAD[:,None,None,None]*np.stack([np.cos(a),np.sin(a)],axis=-1)
        e,n = np.moveaxis(xy@np.linalg.inv(rot).T,-1,0)
        counts = []
        for tag in ('survey','centre'):
            p = coordinates(row,tag)
            d = sc.separation(p).arcmin
            assert min(sp.separation(p).arcmin)>2
            for tile in TILES[key]:
                images.append(dict(id=key,origin=tag,s4g=cat[d.argmin()]['object'],sep_arcmin=d.min(),
                                   **light(wise/f'{key}-{tile}.fits.gz',tile,p,rot)))
            sky = SkyCoord(e*u.arcsec,n*u.arcsec,frame=p.skyoffset_frame()).icrs
            iy,ix = w.world_to_array_index(sky)
            assert min(ix.min(),iy.min())>=0 and ix.max()<data.shape[1] and iy.max()<data.shape[0]
            v = data[iy,ix]
            ok = (np.isfinite(v)&(v>0)).all(axis=1)
            counts.append(ok.all(axis=1))
            rings.extend(dict(id=key,origin=tag,r_arcsec=r,pairs=k) for r,k in zip(RAD,ok.sum(axis=1)))
        valid = np.logical_and(*counts)
        mids = [int(RAD[j]) for j in range(step,len(RAD)-step) if valid[[j-step,j,j+step]].all()]
        summary.append(dict(id=key,galaxy=row['galaxy'],beam=beam,step=step*16,
                            common_rings=valid.sum(),triplets=len(mids),middle_arcsec=' '.join(map(str,mids))))
    assert len(summary)==4 and len(images)==10
    for name,rows in [('summary',summary),('rings',rings),('light',images)]:
        save(out/(name+'.csv'),rows)
    print('S4G entries',len(cat))
    print((out/'summary.csv').read_text(),end='')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
