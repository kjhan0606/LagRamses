"""Measure available native grz area when an overlapping brick lacks one band."""
import csv
import json
from pathlib import Path

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import rar_paper2_wallaby_optical_geometry as geo

NAMES=('WALLABY J130311-172230','WALLABY J130323-172339','WALLABY J131331-160600')
EDGES=np.arange(0.,72.1,12.)


def indexed(path, keys):
    with open(path,newline='') as f:
        rows=list(csv.DictReader(f))
    out={tuple(r[k] for k in keys):r for r in rows}
    if len(out)!=len(rows):
        raise ValueError(f'Duplicate keys: {path}')
    return out


def main():
    native=indexed('native_manifest.csv',('name',))
    sources=indexed('merged_audit.csv',('name',))
    assets=indexed('ancillary_manifest.csv',('brick','product'))
    base=Path('/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_profiles_1773173/products')
    rows=[]
    details=[]
    for name in NAMES:
        receipt=native[name,]
        source=sources[name,]
        if receipt['status']!='downloaded':
            raise ValueError('Native cutout unavailable')
        path=geo.verified(base/'native'/receipt['file'],receipt)
        counts=np.zeros(len(EDGES)-1,dtype=np.int64)
        used=[]
        dropped=[]
        nearest=[]
        valid_total=0
        diagnostics=[]
        cached={}
        def asset(brick,product):
            key=(brick,product)
            if key not in cached:
                record=assets[key]
                if record['status']!='downloaded':
                    raise ValueError(f'Missing {brick} {product}')
                cached[key]=geo.verified(base/'ancillary'/record['file'],record)
            return cached[key]
        with fits.open(path,memmap=True) as hdus:
            for key,group in geo.group_hdus(hdus).items():
                brick=key[0]
                if set(group)!={(band,kind) for band in 'grz' for kind in ('image','invvar')}:
                    dropped.append(brick)
                    continue
                h=group['r','image'].header
                shape=group['r','image'].shape
                mask=geo.crop_asset(asset(brick,'maskbits'),h,'MASKBITS')
                valid=(mask & geo.BAD)==0
                record=dict(brick=brick,total_pixels=int(mask.size),primary_pixels=int(np.count_nonzero((mask & 1)==0)),
                            unmasked_pixels=int(np.count_nonzero(valid)))
                for band in 'grz':
                    image,ivar=group[band,'image'],group[band,'invvar']
                    for member in (image,ivar):
                        geo.matching_wcs(h,member.header,0,0,shape)
                    a=np.asarray(image.data,dtype=np.float32)
                    w=np.asarray(ivar.data,dtype=np.float32)
                    psf=geo.crop_asset(asset(brick,f'psfsize-{band}'),h,1)
                    valid &= np.isfinite(a)&np.isfinite(w)&(w>0)&np.isfinite(psf)&(psf>0)
                    record[f'valid_after_{band}']=int(np.count_nonzero(valid))
                diagnostics.append(record)
                y,x=np.where(valid)
                east,north=geo.offsets(WCS(h).celestial,x,y,float(source['ra']),float(source['dec']))
                distance=np.hypot(east,north)
                counts+=np.histogram(distance,bins=EDGES)[0]
                valid_total+=int(len(distance))
                if len(distance):
                    nearest.append(float(np.min(distance)))
                used.append(brick)
        if not used or not dropped:
            raise ValueError(f'Unexpected complete/incomplete groups for {name}')
        for lo,hi,n in zip(EDGES[:-1],EDGES[1:],counts,strict=True):
            expected=np.pi*(hi*hi-lo*lo)/geo.PIXEL**2
            coverage=float(n/expected)
            if coverage>1.02:
                raise ValueError('Duplicate or misregistered primary pixels')
            rows.append(dict(name=name,inner_arcsec=float(lo),outer_arcsec=float(hi),
                             valid_pixels=int(n),nominal_area_fraction=coverage))
        details.append(dict(name=name,complete_bricks=sorted(set(used)),excluded_incomplete_bricks=sorted(set(dropped)), valid_pixels=valid_total, nearest_valid_arcsec=min(nearest) if nearest else None, brick_diagnostics=diagnostics))
    with open('coverage.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    Path('summary.json').write_text(json.dumps(dict(description='Catalog-centered circular annuli; grz and PSF common valid pixels.',
        targets=details,limitations='Image coverage only; no photometric fit, source separation, galaxy eligibility or kinematics.'),indent=2)+'\n')


if __name__=='__main__':
    main()
