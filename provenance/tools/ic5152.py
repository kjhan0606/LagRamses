"""IC 5152. Two exploratory triplets, two centres, fixed sky, no velocities."""
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import label
from lvhis_na import read,save,position
from eso_pair_sources import stars,axes,positions,RAYS,HI_MASS_PER_FLUX,HELIUM_FACTOR
from eso_pair_forces import (UNIT_DENSITY,discrete_reference,A0_CGS,UNITS_TIME_S,
    sample,relative,halo_parameters,dm_v2,M_PER_KPC,empirical_rar)
from ddo52_fixed_field import KPC_CM,MSUN_G
from n13bounds import optimum
from n13flux import lower

ROOT = Path('provenance/results')
D = 1.97
SCALE = D*1000*np.deg2rad(1/3600)
R = np.array([[88,168,248],[104,184,264]])
ROT = axes(46,94)
ANGLE = RAYS[0]*np.pi/32
UNIT = np.column_stack([np.cos(ANGLE),np.sin(ANGLE)])

def maps(folder,sub):
    cat, = read(folder/'ic5152.csv')
    lv, = [a for a in read(ROOT/'lvhis_1759922/screen.csv') if a['id']=='78']
    ref, = [a for a in read(ROOT/'lvhis_na_1759984/screen.csv') if a['id']=='78']
    assert int(ref['spacing'])==80 and int(ref['inc'])==46 and int(ref['pa'])==94
    np.testing.assert_array_equal(R[:,1],np.fromstring(ref['wide_mids'],sep=' '))
    p3,ss,ms,audit = stars(folder,cat,D)
    print('stars', {k:v for k,v in audit.items() if np.isscalar(v)},flush=True)
    im,h = fits.getdata(folder/'LVHIS078.na.mom0.fits',header=True)
    im = im.squeeze()
    assert im.ndim==2 and h['BUNIT'].upper()=='JY/BEAM.KM/S'
    w = WCS(h).celestial
    area = abs(np.linalg.det(w.pixel_scale_matrix))
    beam = np.pi*h['BMAJ']*h['BMIN']/(4*np.log(2))
    positive = np.isfinite(im)&(im>0)
    regions,num = label(positive)
    other,_ = label(positive,np.ones((3,3)))
    a,b = (w.world_to_array_index(position(v)) for v in (lv,cat))
    core = regions==regions[a]
    assert regions[a]==regions[b]>0 and np.array_equal(core,other==other[a])
    assert num==143 and core.sum()==11276
    j,i = np.nonzero(core)
    flux = im[j,i].astype(float)*area/beam
    print('flux signed/central/published',np.nansum(im,dtype=float)*area/beam,flux.sum(),98.4,flush=True)
    assert abs(flux.sum()/98.4-1)<.1
    offsets = (np.arange(sub)+.5)/sub-.5
    dx,dy = np.meshgrid(offsets,offsets)
    sky = w.pixel_to_world((i[:,None]+dx.ravel()).ravel(),(j[:,None]+dy.ravel()).ravel())
    mg = np.repeat(flux,sub**2)*HI_MASS_PER_FLUX*D**2*HELIUM_FACTOR/sub**2
    for name,o in [('LVHIS',position(lv)),('S4G',position(cat))]:
        yield name,(positions(ss,o,ROT)*SCALE,ms),(positions(sky,o,ROT)*SCALE,mg),98.4/flux.sum()

def project(src,box,n):
    # Fixed fine raster aligned to the midplane, downsample by exact sums.
    xy,mass = src
    pitch = 1/32
    size = int(box/pitch)
    assert size%n==0 and np.isfinite(xy).all() and np.min(mass)>=0
    index = xy/pitch+(size-1)/2
    i,j = np.floor(index).astype(int)
    assert min(i.min(),j.min())>=0 and max(i.max(),j.max())+1<size
    u,v = index-[i,j]
    out = np.zeros((size,size))
    for a,wx in enumerate([1-u,u]):
        for b,wy in enumerate([1-v,v]):
            np.add.at(out,(i+a,j+b),mass*wx*wy)
    axis = (np.arange(size)-(size-1)/2)*pitch
    np.testing.assert_allclose([out.sum(1)@axis,out.sum(0)@axis],xy@mass,atol=1e-9*mass.sum())
    result = out.reshape(n,size//n,n,size//n).sum((1,3))
    np.testing.assert_allclose(result.sum(),mass.sum(),rtol=1e-11)
    return result

def fields(s,g,box,n,*,return_planes=False):
    length = box*KPC_CM
    mass = UNIT_DENSITY*length**3/MSUN_G
    rho = np.zeros((n,n,n))
    for image,height in [(s,.30),(g,.20)]:
        edge = abs(np.arange(n)-(n-1)/2)-.5
        dz = box/n/height
        fractions = .5*np.exp(-edge*dz)*(-np.expm1(-dz))
        np.testing.assert_allclose(fractions.sum(),-np.expm1(-box/(2*height)),rtol=1e-12)
        rho += image[:,:,None]*(fractions*n**3/mass)
    np.testing.assert_allclose(rho.mean()*mass,s.sum()+g.sum(),rtol=1e-10)
    radii = R.ravel()*SCALE
    gn,gq = discrete_reference(rho,1/n,A0_CGS*UNITS_TIME_S**2/length)
    geometry = dict(unit_length_cm=length)
    if return_planes:
        from ngc1744_forces import midplane
        return midplane(gn,geometry),midplane(gq,geometry)
    b,c = sample(gn,radii,geometry)
    q,d = sample(gq,radii,geometry)
    h = dm_v2(radii,*halo_parameters(s.sum(),0.,0.))*1e6/(radii*M_PER_KPC)
    assert np.all(h>0)
    def pairs(f):
        return f[0][:,RAYS].reshape(2,3,2,11)
    return pairs(b),pairs(q),pairs(relative(b,c)),pairs(relative(q,d)),h.reshape(2,3)

def main(folder,box,n,sub):
    print('box kpc, cells, subpixels per axis',box,n,sub)
    rows,bounds = [],[]
    archive = dict(radius_arcsec=R,rays=RAYS)
    for key,star,gas,f in maps(folder,sub):
        s,g = project(star,box,n),project(gas,box,n)
        print('masses',key,s.sum(),g.sum(),flush=True)
        for ml in (.5,.7):
            b,q,br,qr,h = fields(s*(ml/.5),g,box,n)
            assert np.isfinite([b,q,br,qr]).all()
            tag = f'{key}_{ml}'
            for name,arr in zip(['b','q','br','qr','h'],[b,q,br,qr,h]):
                archive[tag+'_'+name] = arr
            for k,r in enumerate(R):
                a,t,c = np.log(r)
                w = np.array([(t-c)/(c-a),1,(a-t)/(c-a)])
                def bend(v):
                    return w@(v[:,0]-v[:,1]).mean(axis=1)
                best = optimum(b[k],UNIT)[0]
                np.testing.assert_allclose(best,optimum(br[k],UNIT)[0],atol=1.e-7)
                for frame,x,y in [('raw',b[k],q[k]),('relative',br[k],qr[k])]:
                    dex = abs(np.log10(x[:,0]/x[:,1])).max() if np.all(x>0) else np.inf
                    diff = bend(y-x-h[k,:,None,None])
                    np.testing.assert_allclose(diff,bend(y-x),atol=1e-23)
                    excess = bend(y-empirical_rar(x)) if np.isfinite(dex) else None
                    rows.append(dict(origin=key,ml=ml,mid=r[1],frame=frame,max_dex=dex,
                                     optimum_dex=best,passed=int(dex<=.05),q_minus_nfw=diff,q_minus_rar=excess))
        p,z = [archive[f'{key}_{ml}_b'] for ml in (.5,.7)]
        st = (z-p)/.2
        for k,r in enumerate(R):
            args = (p[k]-.5*st[k],st[k],UNIT,.5/max(f,1),.7/min(f,1))
            lo,hi,ratio = lower(*args)
            bounds.append(dict(origin=key,mid=r[1],gas_factor=f,low=lo,high=hi,ratio=ratio))
            print(bounds[-1],flush=True)
    assert len(rows)==16 and len(bounds)==4
    save('screen.csv',rows)
    save('bounds.csv',bounds)
    np.savez_compressed('fields.npz',**archive)

if __name__=='__main__':
    main(Path(sys.argv[1]),*map(int,sys.argv[2:]))
