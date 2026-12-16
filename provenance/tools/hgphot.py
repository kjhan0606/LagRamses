"""Project the measured HALOGAS beam ellipse into the S4G isophote planes."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from lvhis_na import read,save,position,triples,SkyCoord,u,WCS
from scipy.ndimage import label


def width(a,b,angle,q):
    c,s = np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))
    M = np.array([[a*c,-b*s],[a*s/q,b*c/q]])
    v = np.linalg.svd(M,compute_uv=False)
    np.testing.assert_allclose(v.prod(),a*b/q)
    assert max(a,b/q)-1e-8<=v[0]<=a/q+1e-8
    return v[0]


np.testing.assert_allclose([width(20,12,ang,.5) for ang in (0,90,180)],[24,40,24])
np.testing.assert_allclose(width(20,20,35,.5),40)
rows,summary = [],[]
for phot in read('provenance/results/hgphot_inputs/phot.csv'):
    name = phot['object']
    base, = [r for r in read('provenance/results/halogas_1762090/screen.csv') if r['name']==name]
    assert name==base['s4g'] and base['neighbours']=='1'
    c = position(phot)
    im,h = fits.getdata(Path(sys.argv[1])/(name+'-HR_coldens.fits'),header=True)
    im = im.squeeze()
    w = WCS(h).celestial
    assert abs(c.separation(w.pixel_to_world(*(w.wcs.crpix-1))).arcsec-float(base['sep']))<.001
    valid = np.isfinite(im)&(im>0)
    comp,n = label(valid)
    take = comp==np.bincount(comp[valid],weights=im[valid]).argmax()
    y,x = np.where(take)
    sky = w.pixel_to_world(x,y).transform_to(c.skyoffset_frame())
    xy = np.column_stack([sky.lon.arcsec,sky.lat.arcsec])
    wt = im[take].astype(float)
    a,b = 3600*h['BMAJ'],3600*h['BMIN']
    for thick in (0.,.2):
        cases = []
        for key in ('1_25p5','1_26p5','2_25p5','2_26p5'):
            pa = float(phot['pa'+key])
            axis = 1-float(phot['ellip'+key])
            q = np.sqrt((axis**2-thick**2)/(1-thick**2))
            exact = width(a,b,h['BPA']-pa,q)
            t = np.deg2rad(pa)
            rot = np.array([[np.sin(t),np.cos(t)],[np.cos(t),-np.sin(t)]])
            rho = np.linalg.norm((xy@rot)/[1,q],axis=1)
            order = np.argsort(rho)
            r95 = rho[order[np.searchsorted(np.cumsum(wt[order]),.95*wt.sum())]]
            r = np.arange(8,int(r95)+1,16)
            phi = np.arange(-5,6)*np.pi/32
            unit = np.column_stack([np.cos(phi),q*np.sin(phi)])@rot
            pts = r[:,None,None]*np.vstack([unit,-unit])[None]
            coord = SkyCoord(pts[:,:,0]*u.arcsec,pts[:,:,1]*u.arcsec,frame=c.skyoffset_frame())
            ii,jj = (np.rint(v).astype(int) for v in w.world_to_pixel(coord))
            ok = (ii>=0)&(jj>=0)&(ii<im.shape[1])&(jj<im.shape[0])
            support = np.zeros_like(ok)
            support[ok] = take[jj[ok],ii[ok]]
            mids = triples(r,support.all(1),32,r95)
            covered = [v for v in mids if v+32<=float(phot['sma'+key])]
            rows.append(dict(name=name,key=key,thick=thick,pa=pa,q=q,major_bound=a/q,ellipse=exact,
                             r95=r95,triples=len(mids),within_light=len(covered),mids=' '.join(map(str,mids))))
            cases.append((set(mids),set(covered),exact,a/q))
        common = set.intersection(*(v[0] for v in cases))
        inside = set.intersection(*(v[1] for v in cases))
        summary.append(dict(name=name,thick=thick,low=min(v[2] for v in cases),
                            high=max(v[2] for v in cases),ellipse=sum(v[2]<=32 for v in cases),
                            bound=sum(v[3]<=32 for v in cases),common=len(common),
                            within=' '.join(map(str,sorted(inside)))))
assert len(rows)==16
save('summary.csv',summary)
save('cases.csv',rows)
