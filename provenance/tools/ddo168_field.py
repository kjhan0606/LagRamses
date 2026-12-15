"""Static DDO 168 gravity from IRAC and H I images at two inclinations."""
import csv
import sys
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import median_filter
from ddo168_beam import match
from ddo133_baryon_inputs import IRAC_SOLAR_FLUX_AT_10PC_JY
from ddo133_field import (volume, STEP, SIZE, KPC_CM, A0_CGS, UNITS_TIME_S,
                          discrete_reference, sample, relative, M_PER_KPC,
                          halo_parameters, dm_v2)
from eso_pair_sources import balanced
from ngc2403_external_halo import write_table

R = np.array([1.24,2.06,2.89])
W = np.array([R[1]-R[2],R[2]-R[0],R[0]-R[1]])/(R[2]-R[0])
D = 4.25
SCALE = D*1000*np.deg2rad(1/3600)
PA = np.deg2rad(95.5)


def samples(image, wcs, centre, aperture, stars=False):
    x0,y0 = wcs.world_to_pixel(centre)
    y,x = np.indices(image.shape)
    east,north = wcs.pixel_scale_matrix @ np.array([(x-x0).ravel(),(y-y0).ravel()])*3600
    r = np.hypot(east,north)
    keep = r < aperture
    if stars:
        sky = np.nanmedian(image.ravel()[(r>145)&(r<180)])
        assert np.isfinite(image.ravel()[r<aperture+9]).all()
        omega = abs(np.linalg.det(wcs.pixel_scale_matrix))*(np.pi/180)**2
        flux = (median_filter(image.astype(float),size=15).ravel()[keep]-sky)*1e6*omega
        mass = flux*0.5*(D*1e5)**2/IRAC_SOLAR_FLUX_AT_10PC_JY
    else:
        mass = image.ravel()[keep]*235600*D**2*1.33
    return east[keep],north[keep],mass


def plane(points, inc, *, scale=SCALE, pa=PA):
    e,n,m = points
    x = scale*(e*np.sin(pa)+n*np.cos(pa))
    y = scale*(e*np.cos(pa)-n*np.sin(pa))/np.cos(np.deg2rad(inc))
    radius = np.hypot(x,y)
    mass, info = balanced(radius,m,np.arange(0,16.25,0.25))
    uv = np.stack([x,y])/STEP+SIZE/2-.5
    ij = np.floor(uv).astype(int)
    assert ij.min()>=0 and ij.max()+1<SIZE
    fx,fy = uv-ij
    grid = np.zeros((SIZE,SIZE))
    for i,wx in enumerate((1-fx,fx)):
        for j,wy in enumerate((1-fy,fy)):
            np.add.at(grid,(ij[1]+j,ij[0]+i),mass*wx*wy)
    axis = (np.arange(SIZE)+.5-SIZE/2)*STEP
    np.testing.assert_allclose(grid.sum(),m.sum(),rtol=1e-10)
    np.testing.assert_allclose([grid.sum(0)@axis,grid.sum(1)@axis],
                               [mass@x,mass@y],atol=1e-10*m.sum())
    return grid,info['removed_negative_fraction']


def solve(stars, gas, box, cells):
    density = volume(stars,gas,box,cells)
    length = box*KPC_CM
    fields = discrete_reference(density,1/cells,A0_CGS*UNITS_TIME_S**2/length)
    profiles = []
    for force in fields:
        values, centre = sample(force,R,dict(unit_length_cm=length))
        radial = values[0].mean(axis=1)
        np.testing.assert_allclose(radial,relative(values,centre)[0].mean(axis=1),atol=1e-24)
        assert (radial>0).all() and np.isfinite(values).all()
        profiles.append(radial)
    return profiles


def run(src, light, out, mode):
    out.mkdir()
    with light.open() as stream:
        row, = [d for d in csv.DictReader(stream) if d['method']=='all']
    origin = SkyCoord(float(row['ra']),float(row['dec']),unit='deg')
    image, h = fits.getdata(src/'UGC08320_irac1.fits',header=True)
    assert h['BUNIT']=='MJy/sr' and h['CHNLNUM']==1
    assert SIZE==512 and STEP==.0625
    st = samples(image,WCS(h).celestial,origin,130,True)
    meshes = dict(base=[(32,128),(32,256)],check=[(48,384),(32,512)])[mode]
    curves, bends = [],[]
    for name in ('NA','R'):
        w,hi = match(src/f'DDO168_{name}_X0_P_R.FITS',13.5)
        gas_points = samples(hi,w,origin,240)
        for inc in (46.5,63.0):
            stars,ns = plane(st,inc)
            gas,ng = plane(gas_points,inc)
            halo = halo_parameters(stars.sum(),0.,0.)
            extra = dm_v2(R,*halo)*1e6/(R*M_PER_KPC)
            for box,cells in meshes:
                key = dict(map=name,inc=inc,box=box,cells=cells)
                print(key,stars.sum(),gas.sum(),flush=True)
                g,q = solve(stars,gas,box,cells)
                models = dict(bar=g,qumond=q,nfw=g+extra)
                contrast = {k:np.log10(v)@W for k,v in models.items()}
                bends.append(dict(**key,stars=stars.sum(),gas=gas.sum(),negative_star=ns,
                                  negative_gas=ng,m200=halo[0],c200=halo[2],**contrast,
                                  gap=contrast['qumond']-contrast['nfw']))
                for i,r in enumerate(R):
                    entry = dict(**key,r_kpc=r)
                    for k,v in models.items():
                        entry[k+'_ms2']=v[i]
                        entry[k+'_kms']=np.sqrt(v[i]*r*M_PER_KPC)/1000
                    curves.append(entry)
    assert len(bends)==8 and len(curves)==24
    write_table(out/'curves.csv',curves)
    write_table(out/'bends.csv',bends)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:4]),sys.argv[4])
