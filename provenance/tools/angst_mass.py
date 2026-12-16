"""Integrated and aperture H I masses using only VLA-ANGST zeroth moments."""
from pathlib import Path
import sys
from hashlib import sha256
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from vla_angst_metadata import read_csv,write_csv

# Ott et al. (2012), Tables 1 and 4 (only integrated flux and mass columns).
OTT = {'DDO99':(2.59,29.7,46.9,47.1),'DDO190':(2.79,22.5,41.3,8.5)}
HI = 235600.  # same conversion as the DDO 154 pipeline
HE = 1.33


def audit(root,meta,light,gas,prior):
    registry = {r['file']:r for r in read_csv(gas/'maps.csv')}
    stellar = {r['object']:r for r in read_csv(meta/'s4g_geometry.csv')}
    support = read_csv(prior/'rings.csv')
    result,profiles,checks = [],[],[]
    for rec in read_csv(gas/'calibration.csv'):
        obj,label = rec['name'],rec['weighting']
        d,ref,quoted,dish = OTT[obj]
        assert rec['conversion_within_3pct']=='1'
        row, = [x for x in read_csv(meta/'screen.csv') if x['name'].replace(' ','')==obj]
        assert float(row['distance_mpc'])==d
        assert abs(236000*d*d*ref/(quoted*1e6)-1)<.01
        geom = stellar[row['s4g_name']]
        center = SkyCoord(float(geom['ra']),float(geom['dec']),unit='deg')
        planes = []
        for suffix in ('','CD'):
            p = root/f'VLA-ANGST_HI_{obj}-{label[:3]}-Mom0{suffix}.fits.gz'
            assert sha256(p.read_bytes()).hexdigest()==registry[p.name]['sha256']
            values,h = fits.getdata(p,header=True)
            planes.append(values[0,0].astype(float))
        v,cd = planes
        w = WCS(h,naxis=2)
        y,x = np.indices(v.shape)
        sky = w.pixel_to_world(x,y).transform_to(center.skyoffset_frame())
        e,n = sky.lon.arcsec,sky.lat.arcsec
        valid = np.isfinite(v)
        common = valid & np.isfinite(cd) & (v>0) & (cd>0)
        area = float(rec['pixel_area_arcsec2'])
        jy = area/float(rec['beam_area_arcsec2'])/1000
        flux = v[valid].sum()*jy
        np.testing.assert_allclose(flux,float(rec['nominal_Jy_kms']),rtol=1e-12)
        m = v*jy*HI*d**2
        total = m[valid].sum()
        pos = m[valid & (m>0)].sum()
        shared = m[common].sum()
        # Independent column integral at the same pixel area and distance.
        col = cd*(np.deg2rad(1/3600)*d*3.08567758149e24)**2*area*1.6735575e-24/1.98847e33
        np.testing.assert_allclose(col[common].sum(),shared,rtol=.005)
        result.append(dict(name=obj,image=label,distance_mpc=d,flux_Jy_kms=flux,ott_flux=ref,
                           relative_to_ott=flux/ref-1,single_dish=dish,relative_to_dish=flux/dish-1,
                           HI_msun=total,HI_He_msun=total*HE,positive_HI=pos,common_HI=shared,
                           column_common_HI=col[common].sum(),column_all_HI=np.nansum(col),
                           negative_HI=total-pos,ott_HI_msun=quoted*1e6))
        configs = [r for r in read_csv(light/'beams.csv') if r['name']==row['name'] and r['weighting']==label]
        assert len(configs)==8
        for cfg in configs:
            q = float(cfg['axis'])
            pa = np.deg2rad(float(cfg['pa_deg']))
            r = np.hypot(e*np.sin(pa)+n*np.cos(pa),(e*np.cos(pa)-n*np.sin(pa))/q)
            key = dict(name=obj,image=label,iso=cfg['isophote'],thickness=cfg['thickness'])
            sums = []
            for radius in (40,72,104):
                inside = r<radius
                ring = (r>=radius-4)&(r<radius+4)
                prev, = [s for s in support if s['name']==row['name'] and s['weight']==label
                         and s['iso']==cfg['isophote'] and s['thickness']==cfg['thickness'] and int(s['radius'])==radius]
                np.testing.assert_allclose([valid[ring].mean(),common[ring].mean()],
                                           [float(prev['finite']),float(prev['common'])],atol=1e-12)
                value = m[inside&valid].sum()
                circ = np.deg2rad(radius/3600)*d*1000
                profiles.append(dict(**key,radius_arcsec=radius,radius_kpc=circ,
                                 finite_area=valid[inside].mean(),signed_HI=value,
                                 positive_HI=m[inside&valid&(m>0)].sum(),common_HI=m[inside&common].sum(),
                                 outside_HI=total-value,inside_fraction=value/total))
                sums.append(value)
            assert 0<sums[0]<sums[1]<sums[2]<total
        for rad in (40,72,104):
            part = [x for x in profiles if x['name']==obj and x['image']==label and x['radius_arcsec']==rad]
            assert len(part)==8
            checks.append(dict(name=obj,image=label,radius_arcsec=rad,radius_kpc=part[0]['radius_kpc'],
                        **{key+'_'+op:func(x[key] for x in part)
                           for key in ('finite_area','signed_HI','inside_fraction','common_HI')
                           for op,func in [('min',min),('max',max)]}))
    assert len(result)==4 and len(profiles)==96
    write_csv(Path('masses.csv'),result)
    write_csv(Path('apertures.csv'),profiles)
    write_csv(Path('ranges.csv'),checks)


if __name__=='__main__':
    assert __debug__
    audit(*map(Path,sys.argv[1:]))
