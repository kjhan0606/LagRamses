"""Stellar mask and background checks on the frozen THINGS sky wedges."""
from pathlib import Path
from hashlib import sha256
from itertools import product
import sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from vla_angst_metadata import read_csv,write_csv,ROOT
from vla_angst_light import ISOPHOTES

base = ROOT/'things_hi_1764139'
meta = ROOT/'things_meta_1764128'
stellar = ROOT/'things_sky'
images = Path(sys.argv[1])
cat = {r['object']:r for r in read_csv(meta/'geometry.csv')}
sky = {r['object']:r for r in read_csv(stellar/'sky.csv')}
rows = [r for r in read_csv(base/'summary.csv') if r['complete']=='1']
pairs = read_csv(base/'pairs.csv')
assert __debug__ and len(rows)==len(sky)==10
summary,manifest,detail = [],[],[]


def coordinates(w,center,shape):
    x0,y0 = [int(round(float(z))) for z in w.world_to_pixel(center)]
    n = int(np.ceil(204/(3600*np.linalg.svd(w.pixel_scale_matrix,compute_uv=False).min())))
    y,x = np.mgrid[max(0,y0-n):min(shape[0],y0+n+1),max(0,x0-n):min(shape[1],x0+n+1)]
    a = w.pixel_to_world(x,y).transform_to(center.skyoffset_frame())
    e,v = a.lon.arcsec,a.lat.arcsec
    r = np.hypot(e,v)
    edge = min(r[0].min(),r[-1].min(),r[:,0].min(),r[:,-1].min())
    assert edge>108
    return x,y,e,v,r,edge


for row in rows:
    name,obj = row['name'],row['stellar']
    geom,s = cat[obj],sky[obj]
    assert all(float(geom[k])==float(s[k]) for k in ('ra','dec'))
    center = SkyCoord(float(s['ra']),float(s['dec']),unit='deg')
    level,err = float(s['sky1']),float(s['esky1'])
    assert err>0
    files = []
    for stage,suffix in [('P1','.phot.1.fits'),('P2','.1.final_mask.fits')]:
        p = images/(obj+suffix)
        data,h = fits.getdata(p,header=True)
        assert data.ndim==2
        files.append((data,h))
        manifest.append(dict(name=name,object=obj,file=p.name,sha256=sha256(p.read_bytes()).hexdigest(),
                             url=f'https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/{obj}/{stage}/{p.name}',
                             bytes=p.stat().st_size,ny=data.shape[0],nx=data.shape[1]))
    (im,h),(mask,_) = files
    assert im.shape==mask.shape and h['BUNIT'].upper()=='MJY/SR'
    x,y,e,v,r,edge = coordinates(WCS(h).celestial,center,im.shape)
    image = im[y,x].astype(float)
    valid = (mask[y,x]==0)&np.isfinite(image)
    angles = np.arctan2(e,v)/(2*np.pi)
    old = (r>=145)&(r<185)&valid
    med = [np.median(image[old&(angles>=j/12)&(angles<(j+1)/12)])
           for j in range(-6,6) if (old&(angles>=j/12)&(angles<(j+1)/12)).sum()>=30]
    delta = (np.median(med)-level)/err if len(med)>=8 and edge>185 else ''
    stats = {}
    for iso,t in product(ISOPHOTES,(0.,.2)):
        q = np.sqrt(((1-float(geom['ellip'+iso]))**2-t**2)/(1-t**2))
        pa = np.deg2rad(float(geom['pa'+iso]))
        rho = np.hypot(e*np.sin(pa)+v*np.cos(pa),(e*np.cos(pa)-v*np.sin(pa))/q)
        for radius in (40,72,104):
            ring = (rho>=radius-4)&(rho<radius+4)
            a,good,light = angles[ring],valid[ring],image[ring]-level
            for bins,phase in product((12,24),(0.,.5)):
                sector = np.floor((a*bins+phase)%bins).astype(int)
                for j in range(bins):
                    take = sector==j
                    use = take&good
                    key = (bins,phase,(j%(bins//2)+.5-phase)*360/bins)
                    cov,lit = stats.setdefault(key,([],[]))
                    cov.append(use.sum()/max(1,take.sum()))
                    if radius==104:
                        lit.append(np.median(light[use])/err if use.any() else -np.inf)
    group = []
    for p in pairs:
        if p['name']!=name:
            continue
        cov,lit = stats[int(p['bins']),float(p['phase']),float(p['pa'])]
        assert len(cov)==48 and len(lit)==16
        group.append(dict(**p,star=min(cov),joint=min(min(cov),float(p['minimum'])),
                          outer_sky_units=min(lit) if np.isfinite(min(lit)) else '',lit=int(min(lit)>1)))
    assert len(group)==36
    detail.extend(group)
    out = dict(name=name,stellar=obj,sky=level,large=err,local=s['ssky1'],old_change_in_esky=delta)
    for cut in (.5,.75):
        group_ok = [p for p in group if p['lit'] and p['joint']>=cut]
        out['n'+str(int(100*cut))] = len(group_ok)
        out['projection'+str(int(100*cut))] = max((float(p['min_projection']) for p in group_ok),default='')
    summary.append(out)
write_csv(Path('manifest.csv'),manifest)
write_csv(Path('pairs.csv'),detail)
write_csv(Path('summary.csv'),summary)
