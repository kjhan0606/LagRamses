"""Validate only VLA-ANGST moment-zero and column-density products."""
from pathlib import Path
from hashlib import sha256
import re
import sys

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from vla_angst_metadata import read_csv,write_csv


def audit(root,meta):
    manifest, report = [],[]
    for obj in ('DDO99','DDO190'):
        row, = [r for r in read_csv(meta/'screen.csv') if r['name'].replace(' ','')==obj]
        center = SkyCoord(row['ra'],row['dec'],unit=('hourangle','deg'))
        for code,label in [('nat','natural'),('rob','robust')]:
            planes = []
            for suffix,unit in [('','JY/B*M/S'),('CD','CM^-2')]:
                name = f'VLA-ANGST_HI_{obj}-{code}-Mom0{suffix}.fits.gz'
                path = root/name
                with fits.open(path,memmap=False) as f:
                    f.verify('exception')
                    h = f[0].header
                    assert h['OBJECT'].strip()==obj and h['BUNIT'].strip()==unit
                    assert f[0].data.shape==(1,1,1024,1024)
                    image = f[0].data[0,0].astype(float)
                    w = WCS(h,naxis=2)
                    assert w.has_celestial
                    planes.append((image,w,h))
                    manifest.append(dict(file=name,url='https://www.vla.nrao.edu/vla-angst/'+name,
                              sha256=sha256(path.read_bytes()).hexdigest(),bytes=path.stat().st_size,
                              unit=unit,finite=int(np.isfinite(image).sum()),positive=int((image>0).sum())))
            (v,w,h),(cd,w2,_) = planes
            points = np.array([[0,0],[1023,1023],[0,1023],[1023,0],[512,512]])
            drift = w.pixel_to_world(*points.T).separation(w2.pixel_to_world(*points.T)).arcsec.max()
            assert drift<.1,drift
            x,y = w.world_to_pixel(center)
            assert abs(x-512)<120 and abs(y-512)<120
            matches = re.findall(r'CLEAN\s+BMAJ=\s*([\d.E+-]+)\s+BMIN=\s*([\d.E+-]+)\s+BPA=\s*([\d.E+-]+)',
                                 '\n'.join(h['HISTORY']))
            a,b,pa = map(float,matches[-1])
            a,b = a*3600,b*3600
            ref = [float(row[label+k]) for k in ('_major_arcsec','_minor_arcsec','_pa_deg')]
            np.testing.assert_allclose([a,b,pa],ref,atol=.055,rtol=0)
            use = (v>0)&(cd>0)&np.isfinite(v)&np.isfinite(cd)
            assert use.sum()>100
            ratio = cd[use]/v[use]
            scale = 1.104e21/(a*b)  # cm^-2 per Jy beam^-1 m s^-1
            p = np.percentile(ratio/scale,[1,50,99])
            area = abs(np.linalg.det(w.pixel_scale_matrix))*3600**2
            beam = np.pi*a*b/(4*np.log(2))
            flux = np.nansum(v)*area/beam/1000
            good = bool(np.max(abs(p-1))<.03)
            print(obj,code,ref,p,flux,flush=True)
            report.append(dict(name=obj,weighting=label,bmaj_arcsec=a,bmin_arcsec=b,bpa_deg=pa,
                         sky_drift_arcsec=drift,common_positive=use.sum(),finite_disagreement=np.sum(np.isfinite(v)!=np.isfinite(cd)),
                         positive_disagreement=np.sum((v>0)!=(cd>0)),pixel_area_arcsec2=area,
                         beam_area_arcsec2=beam,nominal_Jy_kms=flux,expected_factor=scale,
                         ratio_p01=p[0],ratio_p50=p[1],ratio_p99=p[2],conversion_within_3pct=int(good)))
    write_csv(Path('maps.csv'),manifest)
    write_csv(Path('calibration.csv'),report)


if __name__=='__main__':
    assert __debug__
    audit(Path(sys.argv[1]),Path(sys.argv[2]))
