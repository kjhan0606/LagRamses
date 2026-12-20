"""Test how ring-mean force ordering transfers to projected circular flow."""
from pathlib import Path
from itertools import combinations,product
from hashlib import sha256
import json
import sys

import numpy as np
from scipy.ndimage import map_coordinates
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS

from angst_beam import SKY,STEP,sky_velocity,first_moment,beam_kernel,read_csv,write_csv
from ngc2403_external_halo import M_PER_KPC,halo_parameters

def load(name):
    return read_csv(Path(name+'.csv'))

maps=Path(sys.argv[1])
screen={r["name"].replace(" ",""):r for r in load('screen')}
geom={r['object']:r for r in load('s4g_geometry')}
calibration=load("angst_hi0_1763900/calibration")
files={r['file']:r['sha256'] for r in load('angst_hi0_1763900/maps')}
beams=load("vla_angst_light_1763831/beams")
slopes=load("angst_pressure_1764029/pressure")
pairs=list(combinations(range(3),2))
projected,support=[],[]

def U(v,i,j):
    return v[j]-np.sqrt(R[j]/R[i])*v[i]

def fit(sky):
    # Least squares for intercept, cos(phi), sin(phi) on the entire ring.
    z=map_coordinates(sky,points,order=1)
    assert np.isfinite(z).all()
    coef,_,rank,_=np.linalg.lstsq(A,z.T,rcond=None)
    assert rank==3 and min(coef[1])>0
    return coef[1]

for name in ("DDO99","DDO190"):
    gal=screen[name]
    centre=geom[gal['s4g_name']]
    center=SkyCoord(float(centre["ra"]),float(centre["dec"]),unit='deg')
    ref,=[r for r in beams if r['name']==gal['name'] and r['isophote']=='1_25p5'
          and r['thickness']=='0.2' and r['weighting']=='natural']
    unit=float(gal['distance_mpc'])*1000*np.deg2rad(1/3600)
    pa=np.deg2rad(float(ref['pa_deg']))
    q=float(ref['axis'])
    sini=np.sqrt(1-q*q)
    east,north=np.meshgrid(SKY,SKY)
    scene=SkyCoord(east,north,unit='arcsec',frame=center.skyoffset_frame()).icrs
    path=maps/f"VLA-ANGST_HI_{name}-nat-Mom0.fits.gz"
    assert sha256(path.read_bytes()).hexdigest()==files[path.name]
    data,header=fits.getdata(path,header=True)
    ix,iy=WCS(header,naxis=2).world_to_pixel(scene)
    image=data[0,0]
    flux=map_coordinates(np.where(np.isfinite(image),np.maximum(image,0),0),[iy,ix],order=1)
    for n,job in ((192,1764066),(384,1764067)):
        d=f"angst_plane_{job}"
        table=load(d+"/fields")
        with np.load(d+"/planes.npz") as planes, np.load(d+"/rays.npz") as rays:
            R,phi,dx=rays["radii"],rays["phi"],float(planes["dx"].item())
            assert n*dx==1536 and R.tolist()==[40,72,104] and len(phi)==360
            x=R[:,None]*np.cos(phi)
            y=R[:,None]*np.sin(phi)*q
            points=(np.array([x*np.cos(pa)-y*np.sin(pa),x*np.sin(pa)+y*np.cos(pa)])-SKY[0])/STEP
            A=np.stack([np.ones_like(phi),sini*np.cos(phi),sini*np.sin(phi)],axis=-1)
            # A solid-body gradient in the sky plane gives U>0. Test deprojection and systemic offset.
            control=5+.3*(east*np.sin(pa)+north*np.cos(pa))*sini
            np.testing.assert_allclose(fit(control),.3*R,rtol=1e-12,atol=0)
            for ml in (.5,.7):
                key=f"1_25p5_0.2_{name}_{ml}_0"
                sel=[r for r in table if r["name"]==name and float(r["ml"])==ml and r["iso"]=="1_25p5"
                     and r["thickness"]=="0.2" and r["sky"]=="0"]
                assert [float(r['arcsec']) for r in sel]==list(R)
                mass,={float(r["stars"]) for r in sel}
                velocities,valid=sky_velocity(planes[key],dx,unit,pa,q,halo_parameters(mass,0.,0.))
                force=np.sqrt(rays[key][1:].mean(axis=2)*R*unit*M_PER_KPC*1e-16)
                np.testing.assert_allclose(force,[[float(s[k]) for s in sel] for k in ['vq','vnfw']],rtol=1e-10)
                # Require all rays to use well-defined model speeds and identical support.
                availability=map_coordinates(valid.astype(float),points,order=1)
                assert availability.min()>.999
                unblurred=np.stack([fit(v) for v in velocities])
                for cal in (s for s in calibration if s['name']==name):
                    kernel=beam_kernel(cal)
                    for label,w in [('uniform',valid.astype(float)),('natural',valid*flux)]:
                        sky=[first_moment(v,w,kernel) for v in velocities]
                        blurred=np.stack([fit(v) for v in sky])
                        for i,j in pairs:
                            row=dict(name=name,mesh=n,ml=ml,inner=int(R[i]),outer=int(R[j]),
                                     beam=cal["weighting"],light=label)
                            for stage,v in [('force',force),('sky',unblurred),('blur',blurred)]:
                                a,b=[U(t,i,j) for t in v]
                                row.update({stage+'_q':a,stage+'_nfw':b,stage+'_gap':a-b})
                            projected.append(row)
                if n!=384:
                    continue
                for weight,spacing,fill,sigma in product(('nat','rob'),(8,16),(0,1),(8,12)):
                    settings=(name,weight,ml,spacing,fill,sigma)
                    subset=[r for r in slopes if (r['name'],r['weight'],float(r['ml']),int(r['spacing_arcsec']),
                            int(r['blank_as_zero']),int(r['sigma_km_s']))==settings]
                    assert [int(r['r_arcsec']) for r in subset]==list(R)
                    terms=np.array([float(r['correction_km2_s2']) for r in subset])
                    np.testing.assert_allclose(terms,[sigma**2*float(r['slope']) for r in subset])
                    shifted=force**2+terms
                    assert shifted.min()>0
                    np.testing.assert_allclose(shifted[0]-shifted[1],force[0]**2-force[1]**2)
                    for i,j in pairs:
                        vq,vn=[U(v,i,j) for v in np.sqrt(shifted)]
                        support.append(dict(name=name,ml=ml,inner=int(R[i]),outer=int(R[j]),
                             weight=weight,spacing=spacing,fill=fill,sigma=sigma,q=vq,nfw=vn,gap=vq-vn))
assert len(projected)==96 and len(support)==192
write_csv(Path("projected.csv"),projected)
write_csv(Path("support.csv"),support)
def span(rows,k):
    return [min(r[k] for r in rows),max(r[k] for r in rows)]
result={}
for name,(i,j) in product(('DDO99','DDO190'),pairs):
    sub=lambda rows:[r for r in rows if (r['name'],r['inner'],r['outer'])==(name,R[i],R[j])]
    result[f'{name}_{R[i]}_{R[j]}']=dict(
        projection={k:span(sub(projected),k) for k in ('force_gap','sky_gap','blur_gap','blur_q','blur_nfw')},
        pressure={k:span(sub(support),k) for k in ('q','nfw','gap')})
print(json.dumps(result,indent=2,allow_nan=False))
