"""Inventory DR9 r-band native image/weight coverage at three pre-existing positions."""
import csv
import hashlib
import io
import json
from pathlib import Path
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen

from astropy.io import fits
import numpy as np

NAMES=('WALLABY J130311-172230','WALLABY J130323-172339','WALLABY J131331-160600')
LIMIT=32*1024**2
URL='https://www.legacysurvey.org/viewer/fits-cutout'


def main():
    with open('merged_audit.csv',newline='') as stream:
        records=list(csv.DictReader(stream))
    sources={r['name']:r for r in records}
    if len(sources)!=len(records) or any(n not in sources for n in NAMES):
        raise ValueError('Unexpected source list')
    targets=[(name,sources[name]) for name in NAMES]
    # Survey documentation example: a service control, not an RAR target.
    targets.append(('survey_documentation_control',{'ra':'190.1086','dec':'1.2005'}))
    out=[]
    rate_limited=False
    for index,(name,src) in enumerate(targets):
        query=urlencode(dict(ra=src['ra'],dec=src['dec'],layer='ls-dr9',bands='r',pixscale=.262,size=512,subimage=1))
        url=URL+'?'+query
        row=dict(name=name,url=url,status='not_attempted' if rate_limited else 'unavailable',extensions=[])
        if not rate_limited:
            try:
                with urlopen(url,timeout=90) as response:
                    if response.headers.get('Content-Length') and int(response.headers['Content-Length'])>LIMIT:
                        raise ValueError('Declared payload exceeds 32 MiB limit')
                    payload=response.read(LIMIT+1)
                if len(payload)>LIMIT or not payload.startswith(b'SIMPLE  ='):
                    raise ValueError('Invalid or oversized FITS response')
                pairs={}
                with fits.open(io.BytesIO(payload),lazy_load_hdus=False) as hdus:
                    for hdu in hdus[1:]:
                        h=hdu.header
                        band=str(h.get('BAND','')).strip()
                        kind=str(h.get('IMAGETYP','')).strip()
                        brick=str(h.get('BRICK','')).strip()
                        if band!='r' or kind not in ('image','invvar') or not brick or hdu.data is None:
                            raise ValueError('Unexpected native extension')
                        key=(brick,h.get('BRICK_X0'),h.get('BRICK_Y0'),*hdu.data.shape)
                        if kind in pairs.setdefault(key,set()):
                            raise ValueError('Duplicate native image extension')
                        pairs[key].add(kind)
                        a=np.asarray(hdu.data)
                        row['extensions'].append(dict(brick=brick,kind=kind,version=str(h.get('VERSION','')),
                            shape=list(a.shape),finite=int(np.count_nonzero(np.isfinite(a))),
                            positive=int(np.count_nonzero(np.isfinite(a)&(a>0))) if kind=='invvar' else None))
                if not pairs or any(v!={'image','invvar'} for v in pairs.values()):
                    raise ValueError('Missing matched image/weight extensions')
                filename=name.replace(' ','_')+'_dr9_r.fits'
                Path(filename).write_bytes(payload)
                row.update(status='downloaded',file=filename,bytes=len(payload),sha256=hashlib.sha256(payload).hexdigest())
            except HTTPError as e:
                row.update(status='http_error',detail=str(e.code))
                if e.code==429:
                    rate_limited=True
            except (URLError,TimeoutError,OSError,ValueError,KeyError) as e:
                row.update(status='unavailable',detail=f'{type(e).__name__}: {e}')
            if index<len(targets)-1 and not rate_limited:
                time.sleep(8)
        out.append(row)
    Path('inventory.json').write_text(json.dumps(dict(targets=out,layer='ls-dr9',band='r',size_pixels=512,
        pixel_scale_arcsec=.262,scope='Native image/weight availability only; no kinematics, mask or PSF validation.'),indent=2)+'\n')


if __name__=='__main__':
    main()
