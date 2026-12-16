"""Joint stellar and H I sky coverage, with no velocity products."""
from pathlib import Path
from hashlib import sha256
import sys

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from vla_angst_metadata import read_csv,write_csv


def audit(root,meta,light,gas,sky):
    maps = {r['file']:r for r in read_csv(gas/'maps.csv')}
    assert len(maps)==8 and all(r['conversion_within_3pct']=='1' for r in read_csv(gas/'calibration.csv'))
    cat = {r['object']:r for r in read_csv(meta/'s4g_geometry.csv')}
    orient = read_csv(light/'beams.csv')
    stars = read_csv(sky/'directions.csv')
    details,summary,rings = [],[],[]
    for obj in ('DDO 99','DDO 190'):
        entry, = [r for r in read_csv(meta/'screen.csv') if r['name']==obj]
        g = cat[entry['s4g_name']]
        center = SkyCoord(float(g['ra']),float(g['dec']),unit='deg')
        measures = [r for r in stars if r['name']==obj]
        assert len(measures)==36
        traces = {}
        for code,label in [('nat','natural'),('rob','robust')]:
            planes = []
            for suffix in ('','CD'):
                name = 'VLA-ANGST_HI_'+obj.replace(' ','')+'-'+code+'-Mom0'+suffix+'.fits.gz'
                p = root/name
                assert sha256(p.read_bytes()).hexdigest()==maps[name]['sha256']
                data,h = fits.getdata(p,header=True)
                assert data.shape==(1,1,1024,1024)
                planes.append(data[0,0].astype(float))
            v,cd = planes
            valid = np.isfinite(v)
            common = valid & np.isfinite(cd) & (cd>0) & (v>0)
            w = WCS(h,naxis=2)
            y,x = np.indices(v.shape)
            offsets = w.pixel_to_world(x,y).transform_to(center.skyoffset_frame())
            east,north = offsets.lon.arcsec,offsets.lat.arcsec
            angle = np.arctan2(east,north)/(2*np.pi)
            geometries = [r for r in orient if r['name']==obj and r['weighting']==label]
            assert len(geometries)==8
            for row in geometries:
                pa = np.radians(float(row['pa_deg']))
                u = east*np.sin(pa)+north*np.cos(pa)
                t = (east*np.cos(pa)-north*np.sin(pa))/float(row['axis'])
                rho = np.hypot(u,t)
                assert min(rho[0].min(),rho[-1].min(),rho[:,0].min(),rho[:,-1].min())>108
                for r in (40,72,104):
                    ring = (rho>=r-4)&(rho<r+4)
                    a,b,c = angle[ring],valid[ring],common[ring]
                    rings.append(dict(name=obj,weight=label,iso=row['isophote'],thickness=row['thickness'],
                                      radius=r,pixels=len(a),finite=b.mean(),common=c.mean(),
                                      positive_median_cm2=np.median(cd[ring&common]) if c.any() else ''))
                    for bins in (12,24):
                        for phase in (0.,.5):
                            ix = np.floor((a*bins+phase)%bins).astype(int)
                            total = np.bincount(ix,minlength=bins)
                            assert min(total)>0
                            for mode,mask in [('finite',b),('common',c)]:
                                fractions = np.bincount(ix[mask],minlength=bins)/total
                                for j in range(bins//2):
                                    key = (bins,phase,(j+.5-phase)*360/bins,label,mode)
                                    traces.setdefault(key,[]).extend((fractions[j],fractions[j+bins//2]))
        selected = []
        for item in measures:
            bins,phase,pa = int(item['sectors']),float(item['phase']),float(item['pa_deg'])
            rec = dict(name=obj,sectors=bins,phase=phase,pa=pa,stars=float(item['minimum_coverage']),
                       lit=int(item['both_above_all']),min_projection=float(item['min_projection']))
            for label in ('natural','robust'):
                for mode in ('finite','common'):
                    vals = traces[bins,phase,pa,label,mode]
                    assert len(vals)==48
                    rec[label+'_'+mode] = min(vals)
                assert rec[label+'_common']<=rec[label+'_finite']
            selected.append(rec)
        details.extend(selected)
        for bins in (12,24):
            for phase in (0.,.5):
                group = [p for p in selected if p['sectors']==bins and p['phase']==phase]
                assert len(group)==bins//2
                for cut in (.5,.75):
                    keep = [p for p in group if p['stars']>=cut and p['lit']]
                    def test(mode):
                        return [p for p in keep if min(p['natural_'+mode],p['robust_'+mode])>=cut]
                    common = test('common')
                    summary.append(dict(name=obj,sectors=bins,phase=phase,cut=cut,stellar=len(keep),
                                        finite=len(test('finite')),common=len(common),
                                        directions_deg=' '.join(str(p['pa']) for p in common)))
    assert len(rings)==96 and len(details)==72
    write_csv(Path('rings.csv'),rings)
    write_csv(Path('pairs.csv'),details)
    write_csv(Path('summary.csv'),summary)


if __name__=='__main__':
    assert __debug__
    audit(*map(Path,sys.argv[1:]))
