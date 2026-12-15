"""Test every wide LVHIS M83 triple against two THINGS moment-zero maps."""
from pathlib import Path
import re
import sys
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy import units as u
from lvhis_na import read, save, triples

def main(base):
    data = Path('provenance/results')
    src = data/'lvhis_na_1759984'
    row, = [r for r in read(src/'screen.csv') if r['id']=='53']
    assert (row['inc'],row['pa'],row['spacing'])==('51','179','144')
    radius = np.arange(8,1209,16)
    old = {(r['origin'],int(r['arcsec'])):r['mask'] for r in read(src/'rings.csv') if r['id']=='53'}
    ref = {(r['weight'],r['origin'],int(float(r['radius']))):r['mask']
           for r in read(data/'m83_1759947/screen.csv')}
    inc,pa = np.deg2rad([51,179])
    a = (np.array([0,32])[:,None]+np.arange(-5,6))*2*np.pi/64
    x = radius[:,None,None]*np.cos(a)
    y = radius[:,None,None]*np.sin(a)*np.cos(inc)
    e,n = np.sin(pa)*x+np.cos(pa)*y,np.cos(pa)*x-np.sin(pa)*y
    centres = {'LVHIS':(204.2539583,-29.8654167),'S4G':(204.253572,-29.865537)}
    valid = np.array([all(old[c,r]=='1'*11 for c in centres) for r in radius])
    mids = triples(radius,valid,144,1208)
    assert len(mids)==33 and mids==list(map(int,row['wide_mids'].split()))
    sample = {}
    rows = []
    for mode in ('NA','RO'):
        im,h = fits.getdata(base/f'NGC_5236_{mode}_MOM0_THINGS.FITS',header=True)
        im = im.squeeze()
        assert im.shape==(1024,1024) and h['BUNIT']=='JY/B*M/S'
        beam, = re.findall(r'CLEAN BMAJ=\s*([0-9.E+-]+)',str(h['HISTORY']))
        assert 0 < float(beam)*3600 <= 144*np.cos(inc)
        w = WCS(h).celestial
        for name,ctr in centres.items():
            origin = SkyCoord(*ctr,unit=u.deg)
            sky = SkyCoord(e*u.arcsec,n*u.arcsec,frame=origin.skyoffset_frame()).icrs
            j,i = w.world_to_array_index(sky)
            inside = (j>=0)&(i>=0)&(j<im.shape[0])&(i<im.shape[1])
            v = np.full(i.shape,np.nan)
            v[inside] = im[j[inside],i[inside]]
            positive = np.isfinite(v)&(v>0)
            for r,b,p in zip(radius,inside,positive):
                mask = ''.join(map(str,p.all(axis=0).astype(int)))
                if r<=248:
                    assert mask==ref[mode,name,r]
                sample[mode,name,r] = (int(b.sum()),int(p.sum()))
                rows.append(dict(weight=mode,origin=name,radius=r,inside=b.sum(),positive=p.sum(),mask=mask))
    out = []
    for m in mids:
        d = dict(mid=m)
        for mode in ('NA','RO'):
            counts = np.array([sample[mode,c,r] for c in centres for r in (m-144,m,m+144)])
            d[mode+'_outside'] = 132-counts[:,0].sum()
            d[mode+'_missing_inside'] = (counts[:,0]-counts[:,1]).sum()
            d[mode+'_pass'] = int(counts[:,1].min()==22)
        d['both'] = d['NA_pass']*d['RO_pass']
        out.append(d)
    save('screen.csv',out)
    save('rings.csv',rows)
    print('replayed',len(ref),'inner masks and',len(mids),'wide triples')
    for k in ('NA_pass','RO_pass','both'):
        print(k,[d['mid'] for d in out if d[k]])
    print('fully inside',sum(d['NA_outside']==d['RO_outside']==0 for d in out))

if __name__=='__main__':
    main(Path(sys.argv[1]))
