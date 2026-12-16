"""Enclosed 3.6 micron light and gas at fixed, velocity-blind apertures."""
from pathlib import Path
from hashlib import sha256
import sys
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from vla_angst_metadata import read_csv, write_csv


def measure(meta, images, gas):
    hashes = {r['file']:r['sha256'] for r in read_csv(meta/'s4g_inputs.csv')}
    stars = {r['object']:r for r in read_csv(meta/'s4g_geometry.csv')}
    profiles = read_csv(Path('profiles.csv'))
    apertures = read_csv(gas/'apertures.csv')
    rows, summary = [], []
    for obj in read_csv(meta/'screen.csv'):
        label = obj['name']
        if label not in ('DDO 99','DDO 190'):
            continue
        name = label.replace(' ','')
        key = obj['s4g_name']
        geom = stars[key]
        src, mask = [images/(key+suffix) for suffix in ('.phot.1.fits','.1.final_mask.fits')]
        for f in (src,mask):
            assert sha256(f.read_bytes()).hexdigest()==hashes[f.name]
        image,h = fits.getdata(src,header=True)
        valid = np.isfinite(image)&(fits.getdata(mask)==0)
        assert h['BUNIT'].upper()=='MJY/SR'
        center = SkyCoord(float(geom['ra']),float(geom['dec']),unit='deg')
        w = WCS(h).celestial
        y,x = np.indices(image.shape)
        sky = w.pixel_to_world(x,y).transform_to(center.skyoffset_frame())
        e,n = sky.lon.arcsec,sky.lat.arcsec
        ey,ex = np.gradient(e)
        ny,nx = np.gradient(n)
        omega = abs(ex*ny-ey*nx)*np.cos(sky.lat.radian)*np.deg2rad(1/3600)**2
        # Adopt the same solar AB magnitude as hgq.py and M/L=0.5.
        factor = omega*1e6/3631*10**(.4*6.02)*(float(obj['distance_mpc'])*1e5)**2*.5
        assert np.all(np.isfinite(factor)&(factor>0))
        (level,mad), = {(float(p['sky_mjy_sr']),float(p['sky_mad_mjy_sr']))
                        for p in profiles if p['name']==label and p['wcs']=='sip'}
        for b in read_csv(Path('beams.csv')):
            if b['name']!=label or b['weighting']!='natural':
                continue
            pa = np.radians(float(b['pa_deg']))
            r = np.hypot(e*np.sin(pa)+n*np.cos(pa),
                         (e*np.cos(pa)-n*np.sin(pa))/float(b['axis']))
            assert min(r[0].min(),r[-1].min(),r[:,0].min(),r[:,-1].min())>136
            direct = mean = med = err = area = seen = 0.
            for outer in range(8,137,8):
                sel = (r>=outer-8)&(r<outer)
                good = valid[sel]
                weights = factor[sel]
                f = image[sel][good].astype(float)-level
                assert len(f)>0
                area += weights.sum()
                seen += weights[good].sum()
                signal = weights[good]@f
                direct += signal
                mean += signal/weights[good].sum()*weights.sum()
                med += signal+np.median(f)*weights[~good].sum()
                err += mad*weights.sum()
                if outer not in (40,72,104,136):
                    continue
                np.testing.assert_allclose(err, factor[r<outer].sum()*mad)
                gases = [1.33*float(a['signed_HI']) for a in apertures
                         if (a['name'],a['iso'],a['thickness'],int(a['radius_arcsec']))==
                            (name,b['isophote'],b['thickness'],outer)]
                assert len(gases)==(2 if outer<=104 else 0)
                assert min(med,mean)>err
                rows.append(dict(name=name,iso=b['isophote'],thickness=b['thickness'],
                                 arcsec=outer,coverage=seen/area,observed=direct,mean_fill=mean,
                                 median_fill=med,sky_shift=err,sky_frac=err/med,
                                 fill_frac=abs(mean-med)/med,
                                 gas_low=min(gases) if gases else '',gas_high=max(gases) if gases else '',
                                 ratio_low=min(gases)/(max(mean,med)+err) if gases else '',
                                 ratio_high=max(gases)/(min(mean,med)-err) if gases else ''))
        for radius in (40,72,104,136):
            group = [v for v in rows if v['name']==name and v['arcsec']==radius]
            assert len(group)==8
            summary.append(dict(name=name,arcsec=radius,coverage_min=min(v['coverage'] for v in group),
                mass_min=min(min(v['mean_fill'],v['median_fill'])-v['sky_shift'] for v in group),
                mass_max=max(max(v['mean_fill'],v['median_fill'])+v['sky_shift'] for v in group),
                max_sky_frac=max(v['sky_frac'] for v in group),max_fill_frac=max(v['fill_frac'] for v in group),
                ratio_min=min(v['ratio_low'] for v in group),ratio_max=max(v['ratio_high'] for v in group)))
    assert len(rows)==64
    write_csv(Path('stars.csv'),rows)
    write_csv(Path('ranges.csv'),summary)


if __name__=='__main__':
    assert __debug__
    measure(*map(Path,sys.argv[1:]))
