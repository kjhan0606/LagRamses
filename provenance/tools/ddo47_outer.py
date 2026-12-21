"""Map-only DDO 47 outer-disc trial. No velocity tables, cubes or moment 1/2 inputs."""
import sys
from pathlib import Path
import numpy as np
from ddo168_field import (SkyCoord,plane,match,volume,KPC_CM,UNITS_TIME_S,A0_CGS,
                          M_PER_KPC,discrete_reference,halo_parameters,write_table)
from rar_apertures import measure

cases = ((.5,256),(1.,256),(2.,256),(1.,512))
if sys.argv[4:] == ['--fine-stellar-masses']:
    cases = ((.5,512),(1.,512),(2.,512))
elif sys.argv[4:]:
    raise SystemExit("Unknown field calculation option")
src,out = map(Path,sys.argv[1:3])
out.mkdir()
i = int(sys.argv[3])
name = ('NA','R')[i%2]
inc = (37.4,30.,55.)[i//2]
D = 5.2
scale = D*1000*np.deg2rad(1/3600)
pa = np.deg2rad(310.)
centre = SkyCoord('07h41m54.6s','+16d48m10s')
w,flux = match(src/f'DDO47_{name}_X0_P_R.FITS',18.)
x0,y0 = w.world_to_pixel(centre)
y,x = np.indices(flux.shape)
e,n = w.pixel_scale_matrix@np.array([(x-x0).ravel(),(y-y0).ravel()])*3600
mask = np.hypot(e,n)<320
gas,neg = plane((e[mask],n[mask],flux.ravel()[mask]*235600*D**2*1.33),inc,scale=scale,pa=pa)
axis = (np.arange(512)-255.5)*.0625
star = np.exp(-np.hypot(axis[:,None],axis)/1.37)
star *= 10**(.4*(4.83+15.5))/star.sum()
angles = np.arange(120,211,15)
r = angles*scale
rows,summary = [],[]
for ml,cells in cases:
    print(inc,name,ml,cells,flush=True)
    halo = halo_parameters(star.sum()*ml,0.,0.)
    g,q = discrete_reference(volume(star*ml,gas,32,cells),1/cells,A0_CGS*UNITS_TIME_S**2/(32*KPC_CM))
    a = measure(g,q,halo,r,0,0,512)
    del g,q
    v = np.sqrt(a*r*M_PER_KPC)/1000
    key = dict(map=name,inc=inc,ml=ml,cells=cells)
    for j,angle in enumerate(angles):
        rows.append(dict(**key,arcsec=angle,r=r[j],bar=a[0,j],q=a[1,j],nfw=a[2,j],
                         vq=v[1,j],vhalo=v[2,j]))
    for label,idx in [('outer',[0,3,6]),('buffer',[2,4,6])]:
        b = np.log10(a[:,idx])@[-.5,1.,-.5]
        gap = b[1]-b[2]
        los = v[:,idx]*np.sin(np.deg2rad(inc))
        np.testing.assert_allclose(gap,2*np.log10(los[1]/los[2])@[-.5,1.,-.5],atol=1e-13)
        # First-order uncertainty for independent 1 km/s projected errors.
        sigma = np.linalg.norm(2*np.array([-.5,1.,-.5])/los[1:]/np.log(10),axis=1)
        summary.append(dict(**key,window=label,stars=star.sum()*ml,gas=gas.sum(),negative=neg,
                            captured=flux.ravel()[mask].sum()/flux.sum(),beam=18/np.cos(np.deg2rad(inc)),
                            spacing=np.diff(angles[idx]).min(),bar=b[0],q=b[1],nfw=b[2],gap=gap,
                            sigma_q=sigma[0],sigma_h=sigma[1],max_sep=abs(gap)/sigma.min()))
assert len(rows)==7*len(cases) and len(summary)==2*len(cases)
write_table(out/'rings.csv',rows)
write_table(out/'summary.csv',summary)
