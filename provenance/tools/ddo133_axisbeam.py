"""Compare DDO 133 H I axes at common angular resolution, no kinematics."""
from pathlib import Path
import sys
import csv
import json
import numpy as np
from scipy.signal import fftconvolve
from ddo133_maps import radio,positions,axes,CENTER,LIGHT,INCLINATION_DEG,SkyCoord,PARENT
from ddo52_hi_common_beam import matching_kernel,beam_covariance
from ddo133_discaxis import save
from rar_disc_frame import phase,angle


def source(data,key):
    sky,m,w,_=radio(data,key)
    x,y=w.world_to_pixel(sky)
    i,j=np.rint(y).astype(int),np.rint(x).astype(int)
    assert np.max(abs(x-j)+abs(y-i))<1.e-5
    img=np.zeros(w.array_shape)
    img[i,j]=m
    np.testing.assert_allclose(img.sum(),m.sum(),rtol=1e-10)
    return img,w


def main(data,old,out):
    out.mkdir()
    meta=json.loads((PARENT/'ddo133_maps.json').read_text())['maps']
    na,rb=[beam_covariance(next(r for r in meta if marker in r['file'])) for marker in ('_NA_','_R_')]
    hi,w=source(data,'robust')
    kernel=matching_kernel(na-rb,w.pixel_scale_matrix*3600)
    blurred=fftconvolve(hi,kernel,mode='same')
    np.testing.assert_allclose(blurred.sum(),hi.sum(),rtol=1e-7)
    with old.open() as f:
        prior={(r['origin'],int(r['pa']),int(r['radius']),r['gas']):r for r in csv.DictReader(f)
               if r['flux']=='signed'}
    p3=SkyCoord(*json.loads((LIGHT/'geometry.json').read_text())['p3_icrs_deg'],unit='deg')
    yy,xx=np.indices(hi.shape)
    x,y=w.world_to_pixel(p3)
    use=np.hypot(xx-x,yy-y)<230
    assert use.sum()>140000
    sky=w.pixel_to_world(xx[use],yy[use])
    rows=[]
    for origin,centre in [('p3',p3),('iorio',CENTER)]:
        for pa in (18,20,22):
            xy=positions(sky,centre,axes(INCLINATION_DEG,pa)).T
            r=np.hypot(*xy.T)
            for radius in range(110,166,11):
                take=(r>=radius-5.5)&(r<radius+5.5)
                raw,matched=[phase(xy[take],image[use][take]) for image in (hi,blurred)]
                def recover(gas):
                    record=prior[origin,pa,radius,gas]
                    return float(record['amp'])*np.exp(-2j*np.deg2rad(float(record['axis'])))
                np.testing.assert_allclose(raw,recover('robust'),atol=1e-10,rtol=0)
                natural=recover('natural')
                rows.append(dict(origin=origin,pa=pa,radius=radius,raw_amp=abs(raw),
                                 matched_amp=abs(matched),natural_amp=abs(natural),
                                 raw_deg=angle(raw),matched_deg=angle(matched),natural_deg=angle(natural),
                                 beam_shift=angle(matched*raw.conjugate()),
                                 before=angle(raw*natural.conjugate()),after=angle(matched*natural.conjugate())))
    save(out/'matched.csv',rows)
    for row in rows:
        if row['pa']==20:
            print(row['origin'],row['radius'],*[round(row[k],3) for k in ('raw_deg','matched_deg','natural_deg','beam_shift','after')])


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
