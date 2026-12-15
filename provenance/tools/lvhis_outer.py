"""LVHIS survey-origin support for the four additional wide-aperture targets."""
from lvhis_na import read, save, position, triples
from pathlib import Path
import sys
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS

# LVHIS Table 6, east of north
PA = {30:139,31:167,66:25,75:79}

def main(folder, audit=None, offsets=None, prefix=''):
    inputs = read('provenance/results/lvhis_1759922/screen.csv')
    selected = {int(v['id']):v for v in read('provenance/results/lvhis_beams_1760971/resolution.csv')
                if int(v['wide_count'])}
    assert set(selected)==set(PA)
    rings,summary = [],[]
    for row in inputs:
        num = int(row['id'])
        if num not in selected:
            continue
        orig = position(row)
        if offsets is not None:
            east,north = offsets[num]
            orig = SkyCoord(east*u.arcsec,north*u.arcsec,frame=orig.skyoffset_frame()).icrs
        path = folder/f'LVHIS{num:03d}.na.mom0.fits'
        im,h = fits.getdata(path,header=True)
        im = im.squeeze()
        assert im.ndim==2 and 'beam' in h['BUNIT'].lower() and 0<h['BMIN']<=h['BMAJ']
        w = WCS(h).celestial
        offset = w.pixel_to_world(*(w.wcs.crpix-1)).separation(orig).arcsec
        inc,pa = np.deg2rad([float(row['inc_deg']),PA[num]])
        beam = h['BMAJ']*3600
        lower = beam/np.cos(inc)
        step = int(np.ceil(lower/16))*16
        outer = int(row['rhi_arcsec'])
        r = np.arange(8,max(249,outer+1),16)
        a = (np.array([0,32])[:,None]+np.arange(-5,6))*2*np.pi/64
        x = r[:,None,None]*np.cos(a)
        y = r[:,None,None]*np.sin(a)*np.cos(inc)
        e,n = np.sin(pa)*x+np.cos(pa)*y, np.cos(pa)*x-np.sin(pa)*y
        pre = selected[num]
        assert step==int(pre['spacing']) and abs(beam-float(pre['major']))<.000051
        assert triples(r,np.ones(len(r),bool),step,outer)==list(map(int,pre['wide_mids'].split()))
        sky = SkyCoord(e*u.arcsec,n*u.arcsec,frame=orig.skyoffset_frame()).icrs
        xf,yf = w.world_to_pixel(sky)
        assert np.isfinite(xf).all() and np.isfinite(yf).all()
        assert w.pixel_to_world(xf,yf).separation(sky).arcsec.max()<.001
        j,i = w.world_to_array_index(sky)
        inside = (j>=0)&(i>=0)&(j<im.shape[0])&(i<im.shape[1])
        v = np.full(j.shape,np.nan)
        v[inside] = im[j[inside],i[inside]]
        support = (np.isfinite(v)&(v>0)).all(axis=1)
        common = support.all(axis=1)
        for rad,m,b in zip(r,support,inside):
            rings.append(dict(id=num,origin='LVHIS',arcsec=rad,inside=b.sum(),pairs=m.sum(),
                              mask=''.join(map(str,m.astype(int)))))
        wider = triples(r,common,step,outer)
        if audit is not None:
            audit(num,path,im,h,w,orig,r,i,j,step,wider)
        summary.append(dict(id=num,name=row['name'],offset=round(offset,3),pa=PA[num],
                            spacing=step,possible=pre['wide_count'],complete=len(wider),
                            mids=' '.join(map(str,wider))))
    assert len(summary)==4
    save(prefix+'rings.csv',rings)
    save(prefix+'screen.csv',summary)
    print(Path(prefix+'screen.csv').read_text())

if __name__=='__main__':
    main(Path(sys.argv[1]))
