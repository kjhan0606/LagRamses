"""NGC 1313 exploratory opposing-ray accelerations, independent of measured speeds."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from lvhis_na import read,save,position
from eso_pair_sources import stars,axes,positions,RAYS,HI_MASS_PER_FLUX,HELIUM_FACTOR
from eso_pair_forces import (deposit,write_map,BOX_KPC,PITCH,SIZE,UNIT_LENGTH_CM,UNIT_DENSITY,
    density_reference,discrete_reference,A0_CGS,UNITS_TIME_S,sample,relative,halo_parameters,
    dm_v2,M_PER_KPC,empirical_rar)

D = 4.07
SCALE = D*1000*np.deg2rad(1/3600)
R = np.arange(120,537,16)
ROT = axes(51,14)
ROOT = Path('provenance/results')

def sources(base,outer):
    cat, = read(base/'ngc1313.csv')
    lv, = [a for a in read(ROOT/'lvhis_1759922/screen.csv') if a['id']=='14']
    ref, = [a for a in read(ROOT/'lvhis_na_1759984/screen.csv') if a['id']=='14']
    assert int(ref['spacing'])==112 and int(ref['pa'])==14 and int(ref['inc'])==51
    np.testing.assert_array_equal(R[7:-7],np.fromstring(ref['wide_mids'],sep=' '))
    assert outer in (300.,float(cat['sma1_25p5']))
    _,ss,ms,audit = stars(base,dict(cat,sma1_25p5=outer),D,restore_edges=outer>300)
    if outer==300:
        _,ss2,ms2,_ = stars(base,dict(cat,sma1_25p5=outer),D,restore_edges=True)
        np.testing.assert_allclose(ms2,ms,rtol=1e-10,atol=1e-7)
        assert ss.separation(ss2).arcsec.max()<1e-6
    print('photometry',audit,flush=True)
    im,h = fits.getdata(base/'LVHIS014.na.mom0.fits',header=True)
    im = im.squeeze()
    assert h['BUNIT'].upper()=='JY/BEAM.KM/S' and im.ndim==2
    w = WCS(h).celestial
    area = abs(np.linalg.det(w.pixel_scale_matrix))
    beam = np.pi*h['BMAJ']*h['BMIN']/(4*np.log(2))
    y,x = np.nonzero(np.isfinite(im)&(im>0))
    gas = w.pixel_to_world(x,y)
    flux = im[y,x].astype(float)*area/beam
    signed = np.nansum(im,dtype=float)*area/beam
    print('gas flux signed, positive, published',signed,flux.sum(),491.3,flush=True)
    assert abs(flux.sum()/491.3-1)<.1
    mg = flux*D**2*HI_MASS_PER_FLUX*HELIUM_FACTOR
    for key,o in [('LVHIS',position(lv)),('S4G',position(cat))]:
        # Reproject all sky pixels relative to each candidate origin. No raster translations.
        yield key,deposit(*(SCALE*positions(ss,o,ROT)),ms),deposit(*(SCALE*positions(gas,o,ROT)),mg)

def fields(star,gas,mesh):
    radii = R*SCALE
    source = dict(box_kpc=BOX_KPC,pixels_per_axis=SIZE,step_kpc=PITCH,unit_density_g_cm3=UNIT_DENSITY,
                  unit_length_cm=UNIT_LENGTH_CM,exponential_heights_kpc=[.30,.20])
    with TemporaryDirectory(dir='.') as tmp:
        packed = Path(tmp)/'source.dat.gz'
        write_map(packed,star,gas,size=SIZE,pitch=PITCH)
        rho = density_reference(packed,source,mesh,[star.sum(),gas.sum()])
    gn,gq = discrete_reference(rho,1/mesh,A0_CGS*UNITS_TIME_S**2/UNIT_LENGTH_CM)
    b,c = sample(gn,radii,source)
    q,d = sample(gq,radii,source)
    halo = halo_parameters(star.sum(),0.,0.)
    h = dm_v2(radii,*halo)*1e6/(radii*M_PER_KPC)
    print('masses, halo, centre',star.sum(),gas.sum(),halo,c,d,flush=True)
    assert np.all(h>0)
    for frame,g,p in [('raw',b[0],q[0]),('relative',relative(b,c)[0],relative(q,d)[0])]:
        yield frame,g[:,RAYS],p[:,RAYS],h

def main(folder,mesh,outer):
    rows,archive = [],dict(radius_arcsec=R,rays=RAYS)
    for origin,star,gas in sources(folder,outer):
        for ml in (.5,.7):
            for frame,g,q,h in fields(star*(ml/.5),gas,mesh):
                assert np.isfinite([g,q]).all() and g.shape==(len(R),2,11)
                tag = f'{origin}_{ml}_{frame}'
                archive[tag+'_g'],archive[tag+'_q'],archive[tag+'_halo'] = g,q,h
                for j in range(7,len(R)-7):
                    idx = np.array([j-7,j,j+7])
                    a,b,c = np.log(R[idx])
                    w = np.array([(b-c)/(c-a),1,(a-b)/(c-a)])
                    np.testing.assert_allclose(w@np.log(R[idx]),0,atol=1e-14)
                    x,y = g[idx],q[idx]
                    def bend(v):
                        return w@(v[:,0]-v[:,1]).mean(axis=1)
                    diff = bend(y-x-h[idx,None,None])
                    np.testing.assert_allclose(diff,bend(y-x),atol=1e-23)
                    ok = (x>0).all()
                    mismatch = abs(np.log10(x[:,0]/x[:,1])).max() if ok else None
                    residual = bend(y-empirical_rar(x)) if ok else None
                    rows.append(dict(origin=origin,ml=ml,frame=frame,mid=R[j],max_dex=mismatch,
                                     passed=int(ok and mismatch<=.05),q_minus_nfw=diff,q_minus_rar=residual))
                group = rows[-13:]
                print(tag,'passes',sum(v['passed'] for v in group),'min dex',
                      min((v['max_dex'] for v in group if v['max_dex'] is not None),default=None),flush=True)
    assert len(rows)==104
    save('screen.csv',rows)
    np.savez_compressed('fields.npz',**archive)

if __name__=='__main__':
    main(Path(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]))
