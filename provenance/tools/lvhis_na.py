"""Coverage of LVHIS natural-weighted moment-zero maps with two origins."""
import csv
from pathlib import Path
import sys
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS

# Position angle east of north, LVHIS Table 6, matched to ATNF map identifiers.
PA = {53:179,14:14,6:45,78:94,9:106,57:21,12:29,77:121,59:54,11:43,
      8:106,19:68,17:150,79:89,58:52,15:40,49:158,81:148}

def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def save(path,rows):
    with open(path,'x') as f:
        w = csv.DictWriter(f,rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def position(row):
    return SkyCoord(float(row['ra']),float(row['dec']),unit=u.deg)

def triples(r,ok,spacing,outer):
    idx = spacing//16
    return [int(r[k]) for k in range(idx,len(r)-idx)
            if r[k-idx]>=spacing and r[k+idx]<=outer and ok[[k-idx,k,k+idx]].all()]

def main(folder,cat):
    inputs = read('provenance/results/lvhis_1759922/screen.csv')
    rows = [r for r in inputs if r['review']=='1']
    assert len(rows)==18 and {int(r['id']) for r in rows}==set(PA)
    stars = read(cat)
    rings,summary = [],[]
    for row in rows:
        num = int(row['id'])
        s, = [a for a in stars if a['object']==row['s4g_nearest']]
        orig = [position(v) for v in [row,s]]
        assert abs(orig[0].separation(orig[1]).arcsec-float(row['s4g_sep_arcsec']))<.001
        path = folder/f'LVHIS{num:03d}.na.mom0.fits'
        im,h = fits.getdata(path,header=True)
        im = im.squeeze()
        assert im.ndim==2 and 'beam' in h['BUNIT'].lower() and 0<h['BMIN']<=h['BMAJ']
        w = WCS(h).celestial
        offset = w.pixel_to_world(*(w.wcs.crpix-1)).separation(orig[0]).arcsec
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
        common = np.ones(len(r),bool)
        for label,o in zip(['LVHIS','S4G'],orig):
            sky = SkyCoord(e*u.arcsec,n*u.arcsec,frame=o.skyoffset_frame()).icrs
            xf,yf = w.world_to_pixel(sky)
            assert np.isfinite(xf).all() and np.isfinite(yf).all()
            assert w.pixel_to_world(xf,yf).separation(sky).arcsec.max()<.001
            j,i = w.world_to_array_index(sky)
            inside = (j>=0)&(i>=0)&(j<im.shape[0])&(i<im.shape[1])
            v = np.full(j.shape,np.nan)
            v[inside] = im[j[inside],i[inside]]
            support = (np.isfinite(v)&(v>0)).all(axis=1)
            common &= support.all(axis=1)
            for rad,m,b in zip(r,support,inside):
                rings.append(dict(id=num,origin=label,arcsec=rad,inside=b.sum(),pairs=m.sum(),
                                  mask=''.join(map(str,m.astype(int)))))
        fixed = triples(r,common,32,248)
        wider = triples(r,common,step,outer)
        summary.append(dict(id=num,name=row['name'],header=h.get('OBJECT',''),offset=round(offset,3),
                            inc=row['inc_deg'],pa=PA[num],rhi=outer,beam=round(beam,4),
                            bound=round(lower,4),fixed_resolved=int(lower<=32),
                            fixed_support=len(fixed),fixed_pass=len(fixed) if lower<=32 else 0,
                            spacing=step,wide_count=len(wider),wide_mids=' '.join(map(str,wider))))
    save('rings.csv',rings)
    save('screen.csv',summary)
    print(Path('screen.csv').read_text())

if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
