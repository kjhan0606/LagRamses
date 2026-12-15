"""LVHIS positive components, sky-area flux and W1 footprint, no velocity data."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import label
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from lvhis_na import read,save,position

src = Path('provenance/results')
root = Path(sys.argv[1])
ref = {30:110.1,31:856.8,66:1624.5,75:103.5}
table = {int(x['id']):x for x in read(src/'lvhis_1759922/screen.csv')}
trial = read(src/'lvhis_w1_1761130/symmetry.csv')
base = {int(x['id']):x for x in read(src/'lvhis_outer_1760979/screen.csv')}
rows,detail = [],[]
wide = len(sys.argv)==3 and sys.argv[2]=='wide'
coverage = []

def tri(a,b,c):
    dot = lambda p,q: (p*q).sum(-1)
    return 2*np.arctan2(abs(dot(a,np.cross(b,c))),1+dot(a,b)+dot(b,c)+dot(c,a))

for row in read(src/'lvhis_origins_1761157/common.csv'):
    num = int(row['id'])
    lv = table[num]
    origin = position(lv)
    sets = [s for s in trial if int(s['id'])==num]
    tile, = {s['tile'] for s in sets}
    stars,h = fits.getdata(root/'lvhis_w1'/(tile+'.fits.gz'),header=True)
    assert h['BAND']==1 and h['COADDID']==tile
    sw = WCS(h).celestial
    h_w1_zp = h.get('MAGZP','')
    if wide and num in (31,66):
        big,bh = fits.getdata(root/'lvhis_wide'/(tile+'.fits.gz'),header=True)
        assert bh['BAND']==1 and bh['COADDID']==tile
        bw = WCS(bh).celestial
        dy,dx = np.indices(stars.shape)
        bx,by = bw.world_to_pixel(sw.pixel_to_world(dx,dy))
        ox,oy = np.rint([bx[0,0],by[0,0]]).astype(int)
        np.testing.assert_allclose(bx,dx+ox,atol=.001,rtol=0)
        np.testing.assert_allclose(by,dy+oy,atol=.001,rtol=0)
        assert ox>=0 and oy>=0
        np.testing.assert_array_equal(stars,big[dy+oy,dx+ox])
        stars,sw = big,bw
    raw,h = fits.getdata(root/'lvhis_beams'/f'LVHIS{num:03d}.na.mom0.fits',header=True)
    im = raw.squeeze().astype(float)
    assert h['BUNIT'].upper()=='JY/BEAM.KM/S' and np.nanmin(im)>=0
    w = WCS(h).celestial
    mask = np.isfinite(im)&(im>0)
    labels,n = label(mask)
    diagonal,_ = label(mask,np.ones((3,3)))
    j,i = np.nonzero(mask)
    corner = w.pixel_to_world(i[:,None]+[-.5,.5,.5,-.5],j[:,None]+[-.5,-.5,.5,.5])
    a,b,c,d = corner.cartesian.xyz.value.transpose(2,1,0)
    area = tri(a,b,c)+tri(a,c,d)
    sr = (np.pi/180)**2
    flat = abs(np.linalg.det(w.pixel_scale_matrix))*sr
    beam = np.pi*h['BMAJ']*h['BMIN']*sr/(4*np.log(2))
    flux = im[mask]*area/beam
    assert np.all(flux>0)
    sums = np.bincount(labels[mask],weights=flux)
    main = sums.argmax()
    pick = labels[mask]==main
    inc,pa = np.deg2rad([float(lv['inc_deg']),float(base[num]['pa'])])
    sig = 235600*1.33*np.cos(inc)*im[mask]/(1e12*beam)
    np.testing.assert_allclose(sig*area*1e12/np.cos(inc),flux*235600*1.33)
    np.savez_compressed(f'gas{num}.npz',x=i[pick],y=j[pick],area_sr=area[pick],
                        flux_jykms=flux[pick],sigma_faceon_msun_pc2=sig[pick])
    mids = np.array(row['mids'].split(),int)
    r = mids[:,None]+int(base[num]['spacing'])*np.array([-1,0,1])
    phi = (np.array([0,32])[:,None]+np.arange(-5,6))*np.pi/32
    x,y = r[:,:,None,None]*np.cos(phi),r[:,:,None,None]*np.sin(phi)*np.cos(inc)
    e,g = x*np.sin(pa)+y*np.cos(pa),x*np.cos(pa)-y*np.sin(pa)
    keep,lit = np.ones((2,len(mids)),bool)
    for s in [dict(east=0,north=0,lo=0)]+sets:
        o = SkyCoord(int(s['east'])*u.arcsec,int(s['north'])*u.arcsec,frame=origin.skyoffset_frame()).icrs
        sky = SkyCoord(e*u.arcsec,g*u.arcsec,frame=o.skyoffset_frame()).icrs
        jj,ii = w.world_to_array_index(sky)
        assert mask[jj,ii].all()
        ok = (labels[jj,ii]==main).all((1,2,3))
        keep &= ok
        jj,ii = sw.world_to_array_index(sky)
        valid = (jj>=0)&(ii>=0)&(jj<stars.shape[0])&(ii<stars.shape[1])
        valid[valid] &= np.isfinite(stars[jj[valid],ii[valid]])
        full = valid.all((1,2,3))
        if wide:
            all_r = np.arange(0,r.max()+1,4)[:,None]
            t = np.arange(720)*np.pi/360
            xx,yy = all_r*np.cos(t),all_r*np.sin(t)*np.cos(inc)
            sky2 = SkyCoord((xx*np.sin(pa)+yy*np.cos(pa))*u.arcsec,
                            (xx*np.cos(pa)-yy*np.sin(pa))*u.arcsec,frame=o.skyoffset_frame()).icrs
            jy,ix = sw.world_to_array_index(sky2)
            good = (jy>=0)&(ix>=0)&(jy<stars.shape[0])&(ix<stars.shape[1])
            good[good] &= np.isfinite(stars[jy[good],ix[good]])
            coverage.append(dict(id=num,origin=s['lo'],outer=r.max(),fraction=good.mean(),
                                 complete=int(good.all()),magzp=h_w1_zp))
        lit &= full
        detail.append(dict(id=num,origin=s['lo'],connected=ok.sum(),covered=full.sum()))
    rows.append(dict(id=num,ref=ref[num],total=flux.sum(),flat=flat*im[mask].sum()/beam,
        main=sums[main],ratio=sums[main]/ref[num],components=n,
        stable_mask=int(np.array_equal(pick,diagonal[mask]==diagonal[mask][pick][0])),
        triples=len(mids),connected=keep.sum(),w1=lit.sum(),both=(keep&lit).sum()))
assert sum(x['triples'] for x in rows)==68
save('flux.csv',rows)
save('origins.csv',detail)
if wide:
    save('coverage.csv',coverage)
