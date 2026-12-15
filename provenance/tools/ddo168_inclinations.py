"""Development-only comparison to the three published DDO 168 rings."""
from pathlib import Path
import sys
import numpy as np
from rar_apertures import centroid, measure
from rar_relative_angle import read, root
from ddo168_field import (fits, WCS, SkyCoord, samples, plane, match, volume, R, W,
                          KPC_CM, UNITS_TIME_S, A0_CGS, M_PER_KPC, discrete_reference,
                          halo_parameters, write_table)

src,light,out,sparc = map(Path,sys.argv[1:5])
inc = [46.5,51.,54.,57.,60.,63.,66.,69.][int(sys.argv[5])]
out.mkdir()
meta, = [s.split() for s in (sparc/'SPARC_Lelli2016c.mrt').read_text().splitlines()
         if s[:11].strip()=='DDO168']
assert meta[:7]==['DDO168','10','4.25','0.21','2','63.0','6.0']
rr,v,err = np.array([list(map(float,s.split()[2:5]))
                     for s in (sparc/'MassModels_Lelli2016c.mrt').read_text().splitlines()
                     if s[:11].strip()=='DDO168' and float(s.split()[2]) in R]).T
np.testing.assert_array_equal(rr,R)
np.testing.assert_array_equal(err,[1.5,1.1,1.7])
assert (v>0).all()
obs = W@np.log10(v*v*1e6/(R*M_PER_KPC))
weights = 2*W*err/(np.log(10)*v)
rho = [0.,.5,.9]
sigma = [np.sqrt(weights@(p**np.abs(np.subtract.outer(np.arange(3),np.arange(3))))@weights)
         for p in rho]
row, = [d for d in read(light) if d['method']=='all']
origin = SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
image,h = fits.getdata(src/'UGC08320_irac1.fits',header=True)
stars,_ = plane(samples(image,WCS(h).celestial,origin,130,True),inc)
halo = halo_parameters(stars.sum(),0.,0.)
rows,profiles = [],[]
for name in ('NA','R'):
    w,hi = match(src/f'DDO168_{name}_X0_P_R.FITS',13.5)
    gas,_ = plane(samples(hi,w,origin,240),inc)
    centres = dict(origin=(0,0),stars=centroid(stars),gas=centroid(gas),
                   total=centroid(stars+gas),px=(.125,0),mx=(-.125,0),py=(0,.125),my=(0,-.125))
    for cells,folder in [(256,'ddo168_field_1755705'),(512,'ddo168_refine_1755712')]:
        print(inc,name,cells,flush=True)
        g,q = discrete_reference(volume(stars,gas,32,cells),1/cells,A0_CGS*UNITS_TIME_S**2/(32*KPC_CM))
        if inc in (46.5,63.):
            ref = [t for t in read(root/folder/'products/curves.csv') if t['map']==name
                   and float(t['inc'])==inc and int(t['box'])==32 and int(t['cells'])==cells]
            np.testing.assert_array_equal([float(t['r_kpc']) for t in ref],R)
            a0 = [[float(t[k+'_ms2']) for t in ref] for k in ('bar','qumond','nfw')]
            np.testing.assert_allclose(measure(g,q,halo,R,0,0,64),a0,rtol=2e-10,atol=1e-24)
        for centre,(x,y) in centres.items():
            key = dict(inc=inc,map=name,cells=cells,centre=centre,x=x,y=y)
            a = measure(g,q,halo,R,x,y,512)
            b = np.log10(a)@W
            gap = b[1]-b[2]
            speed = np.sqrt(a*R*M_PER_KPC)/1000
            np.testing.assert_allclose(2*np.log10(speed[1]/speed[2])@W,gap,atol=1e-13)
            for i,r in enumerate(R):
                profiles.append(dict(**key,r=r,observed=v[i],error=err[i],q=speed[1,i],nfw=speed[2,i]))
            for p,s in zip(rho,sigma):
                rows.append(dict(**key,rho=p,obs=obs,sigma=s,qumond=b[1],nfw=b[2],gap=gap,
                                 separation=abs(gap)/s,q_res=(obs-b[1])/s,h_res=(obs-b[2])/s))
        del g,q
assert len(rows)==96 and np.isfinite(sigma).all()
write_table(out/'summary.csv',rows)
write_table(out/'profiles.csv',profiles)
