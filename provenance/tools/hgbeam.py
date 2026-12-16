"""Project the measured HALOGAS beam ellipse into the provisional disc plane."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from lvhis_na import read,save


def width(a,b,angle,q):
    c,s = np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))
    M = np.array([[a*c,-b*s],[a*s/q,b*c/q]])
    v = np.linalg.svd(M,compute_uv=False)
    np.testing.assert_allclose(v.prod(),a*b/q)
    assert max(a,b/q)-1e-8<=v[0]<=a/q+1e-8
    return v[0]


np.testing.assert_allclose([width(20,12,ang,.5) for ang in (0,90,180)],[24,40,24])
np.testing.assert_allclose(width(20,20,35,.5),40)
rows = []
for z in read('provenance/results/halogas_1762090/screen.csv'):
    name = z['name']
    h = fits.getheader(Path(sys.argv[1])/(name+'-HR_coldens.fits'))
    a,b = 3600*h['BMAJ'],3600*h['BMIN']
    q,pa = float(z['q']),float(z['pa'])
    np.testing.assert_allclose(a/q,float(z['projected']))
    if 'BPA' not in h:
        rows.append(dict(name=name,angle='',exact='',coarse=a/q,min5='',max5='',eligible=0))
        continue
    angle = float(h['BPA'])-pa
    exact = width(a,b,angle,q)
    inc = np.rad2deg(np.arccos(q))
    widths = [width(a,b,angle+da,np.cos(np.deg2rad(i)))
              for da in range(-5,6) for i in inc+np.arange(-5,6) if 0<=i<90]
    eligible = float(z['prior_arcsec'])>120 and z['neighbours']=='1' and int(z['triples'])>0
    rows.append(dict(name=name,angle=(angle+90)%180-90,exact=exact,coarse=a/q,
                     min5=min(widths),max5=max(widths),eligible=int(eligible and exact<=32)))
assert len(rows)==24
save('beam.csv',rows)
