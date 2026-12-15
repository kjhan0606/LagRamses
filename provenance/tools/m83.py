"""M83 integrated intensity coverage only. No spectral or velocity products."""
from pathlib import Path
import csv
import re
import sys
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy import units as u

base = Path(sys.argv[1])
r = np.arange(8.,249.,16.)
angle = (np.array([0,32])[:,None]+np.arange(-5,6))*2*np.pi/64
inc,pa = np.deg2rad([51.,179.])
x = r[:,None,None]*np.cos(angle)
y = r[:,None,None]*np.sin(angle)*np.cos(inc)
east = np.sin(pa)*x + np.cos(pa)*y
north = np.cos(pa)*x - np.sin(pa)*y
common = np.ones(len(r),bool)
rows = []
p = np.genfromtxt(base/'NGC5236.1fx2a_noclean_fin.dat',usecols=(50,1,2,0))
p = p[np.isfinite(p[:,0]) & (p[:,0]>0)]
np.testing.assert_allclose(p[:,0],.75*p[:,3],rtol=2e-6)
assert np.all(np.diff(p[:,0])>0)
centres = {'LVHIS':(204.2539583,-29.8654167),'S4G':(204.253572,-29.865537)}
for mode in ['NA','RO']:
    im,h = fits.getdata(base/f'NGC_5236_{mode}_MOM0_THINGS.FITS',header=True)
    im = im.squeeze()
    assert im.shape==(1024,1024) and h['BUNIT']=='JY/B*M/S'
    w = WCS(h).celestial
    beam, = re.findall(r'CLEAN BMAJ=\s*([0-9.E+-]+)',str(h['HISTORY']))
    beam = float(beam)*3600
    assert 0 < beam <= 32*np.cos(inc)
    for name,ctr in centres.items():
        origin = SkyCoord(*ctr,unit=u.deg)
        sky = SkyCoord(east*u.arcsec,north*u.arcsec,frame=origin.skyoffset_frame()).icrs
        j,i = w.world_to_array_index(sky)
        assert min(i.min(),j.min())>=0 and max(i.max(),j.max())<1024
        ok = np.isfinite(im[j,i]) & (im[j,i]>0)
        mask = ok.all(axis=1)
        common &= mask.all(axis=1)
        for radius,m in zip(r,mask):
            k = np.argmin(abs(p[:,0]-radius))
            assert abs(p[k,0]-radius)<0.1 and np.isfinite(p[k,1:3]).all()
            rows.append([mode,beam,name,radius,m.sum(),''.join(map(str,m.astype(int))),p[k,1],p[k,2]])
        print(mode,beam,name,mask.sum(axis=1).tolist())
with open('screen.csv','x') as f:
    wri = csv.writer(f,lineterminator='\n')
    wri.writerow(['weight','beam_arcsec','origin','radius','pairs','mask','p3_intensity','p3_error'])
    wri.writerows(rows)
print('common rings',r[common])
print('eligible triples',[(int(t),int(t+32),int(t+64)) for k,t in enumerate(r[:-4])
                          if t>=32 and common[k:k+5:2].all()])
