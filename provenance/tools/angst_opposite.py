"""Opposite-sector light coverage across three pre-existing angular apertures."""
from pathlib import Path
import hashlib
import sys

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from vla_angst_light import FIRST_TRIPLE
from vla_angst_metadata import read_csv,write_csv


def check(obj, geom, images, profiles, beams, *, sky_angles=False):
    name = obj['name']
    key = obj['s4g_name']
    image,h = fits.getdata(images/(key+'.phot.1.fits'),header=True)
    mask = fits.getdata(images/(key+'.1.final_mask.fits'))
    assert mask.shape==image.shape and h['BUNIT'].upper()=='MJY/SR'
    valid = np.isfinite(image)&(mask==0)
    center = SkyCoord(float(geom['ra']),float(geom['dec']),unit='deg')
    w = WCS(h).celestial
    y,x = np.indices(image.shape)
    world = w.pixel_to_world(x,y).transform_to(center.skyoffset_frame())
    east,north = world.lon.arcsec,world.lat.arcsec
    groups = [r for r in beams if r['name']==name and r['weighting']=='natural']
    assert len(groups)==8
    for row in groups:
        pa = np.radians(float(row['pa_deg']))
        u = east*np.sin(pa)+north*np.cos(pa)
        v = (east*np.cos(pa)-north*np.sin(pa))/float(row['axis'])
        r = np.hypot(u,v)
        angle = np.arctan2(east,north)/(2*np.pi) if sky_angles else np.arctan2(v,u)/(2*np.pi)
        # Reject a clipped aperture rather than counting only its visible pixels.
        assert min(r[0].min(),r[-1].min(),r[:,0].min(),r[:,-1].min())>108
        selected = [p for p in profiles if p['wcs']=='sip' and
                    all(row[k]==p[k] for k in ('name','isophote','thickness'))]
        assert tuple(int(p['radius_arcsec']) for p in selected)==FIRST_TRIPLE
        sky = float(selected[0]['sky_mjy_sr'])
        mad = float(selected[0]['sky_mad_mjy_sr'])
        rings = []
        for radius,p in zip(FIRST_TRIPLE,selected):
            use = (r>=radius-4)&(r<radius+4)
            good = valid[use]
            flux = image[use]-sky
            np.testing.assert_allclose([good.mean(),np.median(flux[good])],
                     [float(p['coverage']),float(p['median_mjy_sr'])],rtol=1e-10,atol=1e-10)
            rings.append((angle[use],good,flux))
        for bins in (12,24):
            for offset in (0.,.5):
                counts,medians = [],[]
                for theta,good,flux in rings:
                    sector = np.floor((theta*bins+offset)%bins).astype(int)
                    total = np.bincount(sector,minlength=bins)
                    assert min(total)>0
                    counts.append(np.bincount(sector[good],minlength=bins)/total)
                    medians.append([np.median(flux[good&(sector==i)]) if np.any(good&(sector==i))
                                    else np.nan for i in range(bins)])
                half = bins//2
                for j in range(half):
                    support = np.array(counts)[:,[j,j+half]]
                    light = np.array(medians)[:,[j,j+half]].astype(float)
                    mean = light.mean(axis=1)
                    # A linear contrast cancels a common additive sky offset.
                    contrast = mean[1]-.5*(mean[0]+mean[2])
                    yield dict(name=name,isophote=row['isophote'],thickness=row['thickness'],
                               sectors=bins,offset_bins=offset,pair=j,min_coverage=support.min(),
                               positive_outer_both=int(np.all(light[2]>0)),
                               above_sky_scatter_outer_both=int(np.all(light[2]>mad)),
                               I40=mean[0],I72=mean[1],I104=mean[2],contrast=contrast,
                               **{f'coverage_{rad}_{side}':support[i,side]
                                  for i,rad in enumerate(FIRST_TRIPLE) for side in range(2)})


def main(meta,images):
    for row in read_csv(meta/'s4g_inputs.csv'):
        file = row['file']
        assert file.endswith(('.phot.1.fits','.1.final_mask.fits')) and Path(file).name==file
        assert hashlib.sha256((images/file).read_bytes()).hexdigest()==row['sha256']
    selected = [r for r in read_csv(meta/'screen.csv') if int(r['metadata_candidate'])]
    cat = {r['object']:r for r in read_csv(meta/'s4g_geometry.csv')}
    assert len(selected)==5 and set(cat)=={r['s4g_name'] for r in selected}
    profiles,beams = [read_csv(Path(k+'.csv')) for k in ('profiles','beams')]
    pairs,summary = [],[]
    for obj in selected:
        subset = list(check(obj,cat[obj['s4g_name']],images,profiles,beams))
        assert len(subset)==288
        pairs.extend(subset)
        for bins in (12,24):
            for cut in (.5,.75):
                results = []
                for phase in (0.,.5):
                    for iso,t in sorted({(p['isophote'],p['thickness']) for p in subset}):
                        rows = [p for p in subset if (p['sectors'],p['offset_bins'],p['isophote'],p['thickness'])==(bins,phase,iso,t)]
                        assert len(rows)==bins//2
                        kept = [p for p in rows if p['min_coverage']>=cut]
                        assert all(np.isfinite(p['contrast']) for p in kept)
                        results.append([len(kept),sum(p['positive_outer_both'] for p in kept),
                                        sum(p['above_sky_scatter_outer_both'] for p in kept)])
                assert len(results)==16
                a = np.array(results)
                summary.append(dict(name=obj['name'],sectors=bins,cut=cut,possible=bins//2,
                               kept_min=a[:,0].min(),kept_max=a[:,0].max(),
                               positive_min=a[:,1].min(),positive_max=a[:,1].max(),
                               above_mad_min=a[:,2].min(),above_mad_max=a[:,2].max()))
    write_csv(Path('opposite.csv'),pairs)
    write_csv(Path('summary.csv'),summary)


if __name__=='__main__':
    assert __debug__
    main(*map(Path,sys.argv[1:]))
