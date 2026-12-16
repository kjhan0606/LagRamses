"""Velocity-blind comparison with previous survey positions and the IRSA S4G catalogue."""
import csv

from pathlib import Path
import sys
from astropy.coordinates import SkyCoord
from astropy import units as u

root = Path('provenance/results')

def read(path,n):
    with open(path) as f:
        cat = list(csv.DictReader(f))
    assert len(cat)==n
    return cat

def coords(cat,a,b,ra=u.deg):
    return SkyCoord([x[a] for x in cat],[x[b] for x in cat],unit=(ra,u.deg))

import hashlib
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import label
from lvhis_na import triples,save
lv = coords(read(root/'lvhis_inputs/positions.csv',87),'ra','dec')
ref = read(root/'rar_feature_sample_20261203/centres.csv',216)
mh = read(root/'mhongoose_centres/geometry.csv',16)
ir = read(sys.argv[1],2352)
prior = coords(ref,'ra_deg','dec_deg')
survey = coords(mh,'survey_ra','survey_dec',u.hourangle)
ring = coords(mh,'centre_ra','centre_dec',u.hourangle)
stars = coords(ir,'ra','dec')
records = []
files = read(root/'halogas_inputs/files.csv',24)
with open('maps.sha256','x') as log:
    for item in files:
        path = Path(sys.argv[2])/item['file']
        assert path.name.endswith('-HR_coldens.fits') and path.stat().st_size==int(item['bytes']),path
        data = path.read_bytes()
        assert hashlib.md5(data).hexdigest()==item['md5'],path
        print(hashlib.sha256(data).hexdigest(),path.name,sep='  ',file=log)
        im,h = fits.getdata(path,header=True)
        im = im.squeeze()
        w = WCS(h).celestial
        assert im.ndim==2
        centre = w.pixel_to_world(*(w.wcs.crpix-1)).icrs
        name = path.name.split('-')[0]
        sep = centre.separation(stars).arcsec
        j = sep.argmin()
        c = stars[j] if sep[j]<=120 else centre
        def prior_sep(pt):
            return min(pt.separation(a).arcsec.min() for a in (prior,survey,ring,lv))
        prev = min(prior_sep(c),prior_sep(centre))
        beam = 3600*float(h['BMAJ'])
        assert 0<3600*h['BMIN']<=beam
        mask = np.isfinite(im)&(im>0)
        lab,num = label(mask)
        power = np.bincount(lab[mask],weights=im[mask])
        assert num>0
        take = lab==power.argmax()
        y,x = np.where(take)
        sky = w.pixel_to_world(x,y).transform_to(c.skyoffset_frame())
        xy = np.column_stack([sky.lon.arcsec,sky.lat.arcsec])
        wt = im[take].astype(float)
        cov = (xy.T*wt)@xy/wt.sum()
        eig,v = np.linalg.eigh(cov)
        assert eig.min()>0
        q = np.sqrt(eig[0]/eig[1])
        pa = np.arctan2(*v[:,1])
        rho = np.linalg.norm((xy@v)/[q,1],axis=1)
        order = np.argsort(rho)
        r95 = rho[order[np.searchsorted(np.cumsum(wt[order]),.95*wt.sum())]]
        radius = np.arange(8,int(r95)+1,16)
        angle = np.arange(-5,6)*np.pi/32
        vec = np.stack([q*np.sin(angle),np.cos(angle)],axis=1)@v.T
        shifts = radius[:,None,None]*np.vstack([vec,-vec])[None]
        points = SkyCoord(shifts[:,:,0]*u.arcsec,shifts[:,:,1]*u.arcsec,frame=c.skyoffset_frame())
        px,py = w.world_to_pixel(points)
        ii,jj = np.rint(px).astype(int),np.rint(py).astype(int)
        ok = (ii>=0)&(jj>=0)&(ii<im.shape[1])&(jj<im.shape[0])
        support = np.zeros_like(ok)
        support[ok] = take[jj[ok],ii[ok]]
        mids = triples(radius,support.all(axis=1),32,r95)
        records.append(dict(name=name,ra=centre.ra.deg,dec=centre.dec.deg,bunit=h.get('BUNIT',''),
                       prior_arcsec=prev,s4g=ir[j]['object'],sep=sep[j],neighbours=int((sep<=120).sum()),
                       major=beam,q=q,pa=np.rad2deg(pa)%180,component=power.max()/power.sum(),
                       r95=r95,projected=beam/q,triples=len(mids),mids=' '.join(map(str,mids)),
                       review=int(prev>120 and (sep<=120).sum()==1 and beam/q<=32 and bool(mids))))
assert any(z['name']=='NGC2403' and z['prior_arcsec']<120 for z in records)
save('screen.csv',records)
for z in records:
    print(z['name'],round(z['prior_arcsec']),z['s4g'],round(z['sep']),round(z['projected'],2),z['triples'],z['review'])
