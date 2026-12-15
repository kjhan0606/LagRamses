"""Change the total stellar mass at fixed light shape and gas map."""
import sys
from pathlib import Path
import csv
import numpy as np
from ddo168_field import (D, R, W, samples, solve, plane, halo_parameters, dm_v2,
                          M_PER_KPC, write_table, fits, WCS, SkyCoord, match)

src, light, out = map(Path, sys.argv[1:])
out.mkdir()
with light.open() as stream:
    coord, = [row for row in csv.DictReader(stream) if row['method']=='all']
origin = SkyCoord(float(coord['ra']),float(coord['dec']),unit='deg')
image,h = fits.getdata(src/'UGC08320_irac1.fits',header=True)
phot = samples(image,WCS(h).celestial,origin,130,True)
results = []
curves = []
for name in ('NA','R'):
    w,hi = match(src/f'DDO168_{name}_X0_P_R.FITS',13.5)
    points = samples(hi,w,origin,240)
    for inc in (46.5,63.):
        raw,_ = plane(phot,inc)
        gas,_ = plane(points,inc)
        for logm in (7.73,7.77):
            target = 10**logm*(D/4.3)**2
            stars = raw*(target/raw.sum())
            np.testing.assert_allclose(stars.sum(),target)
            g,q = solve(stars,gas,32,256)
            for mode,anchor in [('linked',target),('fixed',raw.sum())]:
                halo = halo_parameters(anchor,0.,0.)
                nfw = g+dm_v2(R,*halo)*1e6/(R*M_PER_KPC)
                key = dict(map=name,inc=inc,logm=logm,halo=mode)
                results.append(dict(**key,mstar=target,ml=.5*target/raw.sum(),m200=halo[0],
                                    bar=np.log10(g)@W,qumond=np.log10(q)@W,nfw=np.log10(nfw)@W,
                                    gap=np.log10(q/nfw)@W))
                for i,r in enumerate(R):
                    curves.append(dict(**key,r_kpc=r,bar=g[i],qumond=q[i],nfw=nfw[i]))
            print(name,inc,logm,flush=True)
assert len(results)==16
write_table(out/'bends.csv',results)
write_table(out/'accelerations.csv',curves)
