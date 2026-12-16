"""THINGS integrated map support for the twelve coordinate candidates."""
from pathlib import Path
from itertools import product
from hashlib import sha256
import re
import sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from vla_angst_metadata import ROOT,read_csv,write_csv
from vla_angst_light import ISOPHOTES,projected_width

path = Path(sys.argv[1])
meta = ROOT/'things_meta_1764128'
rows = [a for a in read_csv(meta/'screen.csv') if int(a['candidate'])]
cat = {a['object']:a for a in read_csv(meta/'geometry.csv')}
assert __debug__ and len(rows)==12
maps,summary,detail = [],[],[]
for row in rows:
    name = row['name']
    geom = cat[row['s4g']]
    center = SkyCoord(float(geom['ra']),float(geom['dec']),unit='deg')
    cases = []
    for iso,t in product(ISOPHOTES,(0.,.2)):
        if not all(geom[k+iso] for k in ('sma','pa','ellip')):
            continue
        axis = 1-float(geom['ellip'+iso])
        if float(geom['sma'+iso])<=0 or not t<axis<=1:
            continue
        cases.append((np.deg2rad(float(geom['pa'+iso])),np.sqrt((axis**2-t**2)/(1-t**2))))
    assert cases
    coverage,widths = {},{}
    for mode in ('NA','RO'):
        f = path/(name.replace(' ','_').upper()+'_'+mode+'_MOM0_THINGS.FITS')
        im,h = fits.getdata(f,header=True)
        im = im.squeeze()
        assert im.ndim==2 and h['BUNIT'].strip().upper()=='JY/B*M/S',(name,h['BUNIT'],im.shape)
        w = WCS(h).celestial
        history = ' '.join(h['HISTORY'])
        a,b,angle = [float(re.findall(k+r'\s*=\s*([\d.E+-]+)',history)[-1]) for k in ('BMAJ','BMIN','BPA')]
        a,b = a*3600,b*3600
        assert 0<b<=a<60
        # Use a cutout that contains every 108 arcsec sky circle.
        x0,y0 = w.world_to_pixel(center)
        x0,y0 = int(round(float(x0))),int(round(float(y0)))
        n = int(np.ceil(130/(3600*np.linalg.svd(w.pixel_scale_matrix,compute_uv=False).min())))
        assert n<=min(x0,y0,im.shape[0]-y0-1,im.shape[1]-x0-1)
        y,x = np.mgrid[y0-n:y0+n+1,x0-n:x0+n+1]
        pos = w.pixel_to_world(x,y).transform_to(center.skyoffset_frame())
        e,v = pos.lon.arcsec,pos.lat.arcsec
        rho = np.hypot(e,v)
        assert min(rho[0].min(),rho[-1].min(),rho[:,0].min(),rho[:,-1].min())>108
        good = np.isfinite(im[y,x])&(im[y,x]>0)
        theta = np.arctan2(e,v)/(2*np.pi)
        widths[mode] = max(projected_width(a,b,np.deg2rad(angle)-pa,q) for pa,q in cases)
        maps.append(dict(name=name,mode=mode,file=f.name,bytes=f.stat().st_size,
                         url='https://things.www3.mpia.de/Data_files/'+f.name,
                         sha256=sha256(f.read_bytes()).hexdigest(),major=a,minor=b,bpa=angle,
                         maximum=widths[mode],unit=h['BUNIT']))
        for pa,q in cases:
            r = np.hypot(e*np.sin(pa)+v*np.cos(pa),(e*np.cos(pa)-v*np.sin(pa))/q)
            for bins,phase in product((12,24),(0.,.5)):
                sector = np.floor((theta*bins+phase)%bins).astype(int)
                for radius in (40,72,104):
                    ring = abs(r-radius)<4
                    total = np.bincount(sector[ring],minlength=bins)
                    hits = np.bincount(sector[ring&good],minlength=bins)
                    frac = hits/np.maximum(total,1)
                    for j in range(bins//2):
                        coverage.setdefault((bins,phase,j),[]).extend((frac[j],frac[j+bins//2]))
    pairs = []
    for (bins,phase,j),values in sorted(coverage.items()):
        assert len(values)==12*len(cases)
        ang = (j+.5-phase)*360/bins
        projection = []
        for pa,q in cases:
            u = np.deg2rad(ang)-pa
            projection.append(abs(np.cos(u))*np.sqrt(1-q*q)/np.hypot(np.cos(u),np.sin(u)/q))
        pairs.append(dict(name=name,bins=bins,phase=phase,pa=ang,
                          minimum=min(values),min_projection=min(projection)))
    assert len(pairs)==36
    detail.extend(pairs)
    full = len(cases)==8 and max(widths.values())<=32
    counts = [sum(p['minimum']>=cut for p in pairs) for cut in (.5,.75)]
    summary.append(dict(name=name,stellar=row['s4g'],geometries=len(cases),na=widths['NA'],ro=widths['RO'],
                        n50=counts[0],n75=counts[1],complete=int(full and counts[0]>0)))
write_csv(Path('maps.csv'),maps)
write_csv(Path('pairs.csv'),detail)
write_csv(Path('summary.csv'),summary)
