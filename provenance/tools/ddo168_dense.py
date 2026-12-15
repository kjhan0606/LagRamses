"""Radial force templates for projected DDO 168 velocity recovery tests."""
import sys
from pathlib import Path
import numpy as np
from rar_apertures import measure
from rar_relative_angle import read
from ddo168_field import (fits,WCS,SkyCoord,samples,plane,match,volume,R,KPC_CM,UNITS_TIME_S,
                          A0_CGS,M_PER_KPC,discrete_reference,halo_parameters,write_table)

src,light,out,archive = map(Path,sys.argv[1:])
out.mkdir()
ref = read(archive)
inc, = {float(t['inc']) for t in ref}
assert inc in (57.,63.,69.)
row, = [d for d in read(light) if d['method']=='all']
origin = SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
image,h = fits.getdata(src/'UGC08320_irac1.fits',header=True)
stars,_ = plane(samples(image,WCS(h).celestial,origin,130,True),inc)
halo = halo_parameters(stars.sum(),0.,0.)
r = np.arange(1,501)/100
rows = []
for name in ('NA','R'):
    w,hi = match(src/f'DDO168_{name}_X0_P_R.FITS',13.5)
    gas,_ = plane(samples(hi,w,origin,240),inc)
    for cells in (256,512):
        print(inc,name,cells,flush=True)
        g,q = discrete_reference(volume(stars,gas,32,cells),1/cells,A0_CGS*UNITS_TIME_S**2/(32*KPC_CM))
        acc = measure(g,q,halo,r,0,0,512)
        speed = np.sqrt(acc*r*M_PER_KPC)/1000
        old = [t for t in ref if t['map']==name and int(t['cells'])==cells and t['centre']=='origin']
        np.testing.assert_array_equal(r[np.searchsorted(r,R)],R)
        for i,k in enumerate(('q','nfw'),1):
            np.testing.assert_allclose(speed[i,np.searchsorted(r,R)],[float(t[k]) for t in old],rtol=1e-10)
        for j,rad in enumerate(r):
            rows.append(dict(inc=inc,map=name,cells=cells,r=rad,bar=speed[0,j],q=speed[1,j],nfw=speed[2,j]))
        del g,q
assert len(rows)==2000
write_table(out/'profiles.csv',rows)
