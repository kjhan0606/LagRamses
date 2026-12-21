"""NGC 1672 outer apertures. Intensity-only sensitivity to unmapped molecular gas."""
import json
from itertools import product
from pathlib import Path
import sys
import numpy as np
from astropy import units as u
from scipy.ndimage import map_coordinates
from ddo52_fixed_field import MSUN_G, KPC_CM
from ic1954_blind import (read, stars, axes, positions, open_registered_images,
    load_maps, HI_MASS_PER_FLUX, HELIUM_FACTOR, mass_weights, ALPHA21,
    M_PER_KPC, A0_CGS, UNITS_TIME_S, UNIT_DENSITY, coefficients, write_csv,
    discrete_reference, halo_parameters, dm_v2, sample, relative, RAYS)
from mhongoose_dr3_photometry import co_support, co_map


def project(xy, mass, n, box):
    # Mass per pixel, [x,y], cell-centred cloud in cell.
    t = xy*n/box + (n-1)/2
    i = np.floor(t).astype(int)
    assert i.min() >= 0 and i.max()+1 < n and np.all(mass >= 0)
    fx, fy = t-i
    surface = np.zeros((n,n))
    for a,b in product(range(2),repeat=2):
        np.add.at(surface,(i[0]+a,i[1]+b),mass*(fx if a else 1-fx)*(fy if b else 1-fy))
    np.testing.assert_allclose(surface.sum(),mass.sum(),rtol=1e-11)
    return surface


def solve(n, box, planes, radii, diagnostics=None):
    length = box*KPC_CM
    unit = UNIT_DENSITY*length**3/MSUN_G
    rho = np.zeros((n,n,n))
    z = np.abs(np.arange(n)-(n-1)/2)-.5
    for plane,h in zip(planes,(.30,.20),strict=True):
        dz = box/n/h
        weights = .5*np.exp(-z*dz)*(-np.expm1(-dz))
        rho += plane[:,:,None]*(n**3/unit)*weights
        if diagnostics is not None and h==.30:
            stellar_weights=weights
    np.testing.assert_allclose(rho.sum()*unit/n**3,sum(p.sum() for p in planes),rtol=1e-10)
    forces = discrete_reference(rho,1/n,A0_CGS*UNITS_TIME_S**2/length)
    values = []
    for force in forces:
        raw, centre = sample(force,radii,dict(unit_length_cm=length))
        if diagnostics is not None:
            fac=length/(100*UNITS_TIME_S**2)
            star=np.einsum('ijkl,jk,l->i',force[:2],planes[0],stellar_weights)*fac
            star/=planes[0].sum()*stellar_weights.sum()
            total=np.einsum('ijkl,jkl->i',force[:2],rho)*fac/rho.sum()
            model=('newton','qumond')[len(values)]
            if model=='newton':
                np.testing.assert_allclose(total,0,atol=1e-21)
            for label,v in [('raw',np.zeros(2)),('centre',centre),('stellar',star),('total',total)]:
                shifted=relative(raw,v)
                np.testing.assert_allclose(shifted[:,:,:32]+shifted[:,:,32:],
                    raw[:,:,:32]+raw[:,:,32:],rtol=0,atol=1e-22)
                for ir,arc in enumerate(angles):
                    radial,tangent=shifted[:,ir]
                    modes=np.fft.rfft(shifted[:,ir],axis=1)/32
                    raw_modes=np.fft.rfft(raw[:,ir],axis=1)/32
                    np.testing.assert_allclose(modes[:,2:],raw_modes[:,2:],rtol=0,atol=1e-22)
                    diagnostics.append(dict(geometry=geometry,mesh=n,box=box,model=model,
                        frame=label,radius=arc,ax=v[0],ay=v[1],nonpositive=int((radial[RAYS]<=0).sum()),
                        min_radial=radial[RAYS].min(),mean_radial=radial[RAYS].mean(),
                        tangent_rms=np.sqrt(np.mean(tangent[RAYS]**2)),
                        full_radial_m2=abs(modes[0,2]),full_tangent_m2=abs(modes[1,2]),
                        full_radial_m1=abs(modes[0,1]),full_tangent_m1=abs(modes[1,1])))
        data = relative(raw,centre)[0][:,RAYS]
        assert np.isfinite(data).all()
        print("directional audit",n,len(values), "nonpositive raw/relative",int((raw[0][:,RAYS]<=0).sum()),int((data<=0).sum()), "min relative",data.min(),"indices",np.argwhere(data<=0).tolist(),flush=True)
        mean = data.mean(axis=(1,2))
        assert np.all(mean>0)  # Only ring means enter the logarithm. Never discard outward rays.
        np.testing.assert_allclose(mean,raw[0][:,RAYS].mean(axis=(1,2)),rtol=1e-10)
        values.append(mean)
    return values


root, inputs, parent = map(Path,sys.argv[1:4])
geometry = sys.argv[4]
beam_rings = sys.argv[-1] == "--beam-rings"
intermediate_rings = beam_rings or sys.argv[-1] == "--intermediate-rings"
if intermediate_rings:
    sys.argv.pop()
frames=sys.argv[5:]==['frames']
resolution=frames or sys.argv[5:]==['resolution']
grids=[(384,192.),(512,192.),(512,256.),(768,192.),(768,288.)] if resolution else [
    (int(n),192.) for n in sys.argv[5:]]
assert grids
ref, = json.loads(parent.read_text())
g = ref['geometries'][geometry]
assert ref['geometries']['joint_coverage']['common_pairs'] == 11 and RAYS.shape == (2,11)
angles = np.array(ref['radii_arcsec'])
np.testing.assert_array_equal(angles,[120,152,184])
target, = (a for a in read(inputs/'targets.csv') if a['id']==ref['id'])
photo, = (a for a in read(inputs/'photometry.csv') if a['object']=='NGC1672')
D = float(target['distance_mpc'])
scale = D*1000*u.arcsec.to(u.rad)
radii = scale*angles
w = coefficients(np.log10(radii))
rot = axes(np.rad2deg(np.arccos(g['q'])),g['pa_deg'])
mh = root/'mhongoose'
centre, sky, sm = stars(mh/'dr3_s4g',photo,D,restore_edges=True)[:3]
folder = mh/'dr3_r05'/ref['id']
manifest = {a['fits_name']:a for a in read(inputs/'files.csv') if a['id']==ref['id']}
open_registered_images(folder,manifest)
hi, flux, _ = load_maps(folder,'r05_t00',distance_mpc=D,source_label=int(ref['hi']['source_mask_label']))
hm = flux*HI_MASS_PER_FLUX*D**2
sx,hx = [positions(s,centre,rot) for s in (sky,hi)]
for xy,m,field in [(sx,sm,'stars'),(hx,hm,'atomic_gas')]:
    mass = [m[np.linalg.norm(xy,axis=0)<=a].sum() for a in angles]
    np.testing.assert_allclose(mass,g[field+'_within_radii_msun'],rtol=1e-9)
files = [root/'phangs_alma'/'ngc1672'/('ngc1672_12m+7m+tp_co21_broad_'+k+'.fits') for k in ('mom0','emom0')]
_, valid, wc = co_support(files)
image, _ = co_map(files[0])
y,x = np.nonzero(valid & (image!=0))
cx = positions(wc.pixel_to_world(x,y),centre,rot)
area = abs(np.linalg.det(wc.pixel_scale_matrix))*(3600*scale*1000)**2
cm = mass_weights(cx,ALPHA21*area*image[y,x].astype(float))
px,py = wc.world_to_pixel(hi)
missing = ~map_coordinates(valid.astype(np.uint8),[py,px],order=0,cval=0).astype(bool)
hr = np.linalg.norm(hx,axis=0)
hm = HELIUM_FACTOR*mass_weights(hx,hm)
extra = missing & (hr>=104) & (hr<200)
cases = {'measured':np.zeros_like(hm),'all':.3*hm*extra}
for a in angles:
    cases[str(int(a))] = .3*hm*extra*(hr>=a-16)*(hr<a+16)
np.testing.assert_allclose(sum(list(cases.values())[2:]),cases['all'])
assert all(m.sum()>0 for m in list(cases.values())[1:])
rows = []
diagnostics=[] if frames else None
if frames:
    cases={'measured':cases['measured']}
for n,box in grids:
    print("grid",n,box,flush=True)
    st = project(sx*scale,sm,n,box)
    gas = project(hx*scale,hm,n,box)+project(cx*scale,cm,n,box)
    for name,m in cases.items():
        planes = [st, gas+project(hx*scale,m,n,box)]
        if intermediate_rings:
            assert diagnostics is None and name == 'measured' and len(grids) == 1
            sampled_angles = np.array([120,136,152,168,184])
            if beam_rings:
                dense = np.arange(80,225,2)
                b,q = solve(n,box,planes,scale*dense)
                write_csv(Path('dense_fields.csv'), [dict(radius_arcsec=int(a), newton_ms2=ba,
                          qumond_ms2=qa) for a,ba,qa in zip(dense,b,q,strict=True)])
                selected = np.searchsorted(dense,sampled_angles)
                np.testing.assert_array_equal(dense[selected],sampled_angles)
                b,q = b[selected],q[selected]
            else:
                b,q = solve(n,box,planes,scale*sampled_angles)
            write_csv(Path('ring_fields.csv'), [dict(radius_arcsec=int(a), newton_ms2=ba,
                      qumond_ms2=qa) for a,ba,qa in zip(sampled_angles,b,q,strict=True)])
            np.testing.assert_array_equal(sampled_angles[::2],angles)
            b,q = b[::2],q[::2]
        else:
            b,q = solve(n,box,planes,radii,diagnostics)
        for ds,dc in product((-.15,0.,.15),(-.11,0.,.11)):
            halo = halo_parameters(sm.sum(),ds,dc)
            h = b+dm_v2(radii,*halo)*1e6/(radii*M_PER_KPC)
            rows.append(dict(geometry=geometry,mesh=n,case=name,co_msun=cm.sum(),extra_msun=m.sum(),
                stellar_offset=ds,concentration_offset=dc,baryon=w@np.log10(b),qumond=w@np.log10(q),
                nfw=w@np.log10(h),gap=w@np.log10(q/h),
                **{f'{model}_{int(a)}_ms2':v for model,acc in [('b',b),('q',q),('h',h)] for a,v in zip(angles,acc)}))
        print(n,name,m.sum(),rows[-5]['gap'],flush=True)
    if resolution:
        assert len(rows)==(9 if frames else 45)
        file=Path(f'forces_{n}_{int(box)}.csv')
        assert not file.exists()
        write_csv(file,rows)
        rows=[]
if frames:
    assert len(diagnostics)==120
    write_csv(Path('frames.csv'),diagnostics)
if not resolution:
    write_csv(Path('forces.csv'),rows)
