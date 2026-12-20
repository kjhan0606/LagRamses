"""Velocity-blind periodic field test for two VLA-ANGST dwarfs."""
from pathlib import Path
from hashlib import sha256
import sys
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from vla_angst_metadata import read_csv, write_csv


from scipy.ndimage import map_coordinates
from analyze_qumond_spherical_reference import discrete_reference,A0_CGS
from ngc2403_external_halo import halo_parameters,dm_v2,G,M_PER_KPC

root = Path('provenance/results')
gas = root/'angst_mass_1763960'
hi = root/'angst_hi0_1763900'
star = root/'angst_star_1763973'
radii = np.array([40,72,104])
phi = np.arange(360)*np.pi/180
rays = np.stack([np.cos(phi),np.sin(phi)])
points = rays[:,None,:]*radii[None,:,None]


def solve(sources,n,dx,unit,planes=None):
    # mass in Msun, length in arcsec, acceleration in 1e-10 m/s^2
    rho = np.zeros((n,n,n))
    scale = G*1e16/M_PER_KPC/unit**2
    for x,y,m,h in sources:
        uv = np.array([x,y])/dx+n/2-.5
        low = np.floor(uv).astype(int)
        assert low.min()>=0 and low.max()<n-1,(uv.min(),uv.max())
        a,b = uv-low
        plane = np.zeros((n,n))
        for i,wx in enumerate((1-a,a)):
            for j,wy in enumerate((1-b,b)):
                np.add.at(plane,(low[0]+i,low[1]+j),m*wx*wy)
        z = abs(np.arange(n)+.5-n/2)-.5
        height = h/unit
        frac = np.exp(-z*dx/height)*(-.5*np.expm1(-dx/height))
        rho += (scale/dx**3)*plane[:,:,None]*frac
    np.testing.assert_allclose(rho.sum()*dx**3/scale,sum(s[2].sum() for s in sources),rtol=1e-10)
    samples = []
    for f in discrete_reference(rho,dx,A0_CGS/1e-8):
        assert np.isfinite(f).all()
        mid = f[:2,:,:,n//2-1:n//2+1].mean(axis=3)
        if planes is not None:
            half = 320//dx
            section = slice(n//2-half,n//2+half)
            planes.append(mid[:,section,section].copy())
        xy = np.stack([map_coordinates(a,points/dx+n/2-.5,order=1) for a in mid])
        samples.append(-np.sum(xy*rays[:,None,:],axis=0))
    return samples


def measure(meta, images, maps, mode, iso='1_25p5', thickness='0.2', *, export=True, planes=None, field_solver=solve,
            gas_weighting="natural"):
    suffix = {"natural": "nat", "robust": "rob"}[gas_weighting]
    hashes = {r['file']:r['sha256'] for r in read_csv(meta/'s4g_inputs.csv')}
    stars = {r['object']:r for r in read_csv(meta/'s4g_geometry.csv')}
    profiles = read_csv(Path('profiles.csv'))
    bank = {}
    rows = []
    for obj in read_csv(meta/'screen.csv'):
        label = obj['name']
        if label not in ('DDO 99','DDO 190'):
            continue
        name = label.replace(' ','')
        key = obj['s4g_name']
        geom = stars[key]
        src, mask = [images/(key+suffix) for suffix in ('.phot.1.fits','.1.final_mask.fits')]
        for f in (src,mask):
            assert sha256(f.read_bytes()).hexdigest()==hashes[f.name]
        image,h = fits.getdata(src,header=True)
        valid = np.isfinite(image)&(fits.getdata(mask)==0)
        assert h['BUNIT'].upper()=='MJY/SR'
        center = SkyCoord(float(geom['ra']),float(geom['dec']),unit='deg')
        w = WCS(h).celestial
        y,x = np.indices(image.shape)
        sky = w.pixel_to_world(x,y).transform_to(center.skyoffset_frame())
        e,n = sky.lon.arcsec,sky.lat.arcsec
        ey,ex = np.gradient(e)
        ny,nx = np.gradient(n)
        omega = abs(ex*ny-ey*nx)*np.cos(sky.lat.radian)*np.deg2rad(1/3600)**2
        # Adopt the same solar AB magnitude as hgq.py and M/L=0.5.
        factor = omega*1e6/3631*10**(.4*6.02)*(float(obj['distance_mpc'])*1e5)**2*.5
        assert np.all(np.isfinite(factor)&(factor>0))
        (level,mad), = {(float(p['sky_mjy_sr']),float(p['sky_mad_mjy_sr']))
                        for p in profiles if p['name']==label and p['wcs']=='sip'}
        b, = [b for b in read_csv(Path('beams.csv')) if b['name']==label
              and (b['weighting'],b['isophote'],b['thickness'])==('natural',iso,thickness)]
        pa = np.radians(float(b['pa_deg']))
        def rotate(x,y):
            return x*np.sin(pa)+y*np.cos(pa),(x*np.cos(pa)-y*np.sin(pa))/float(b['axis'])
        x,y = rotate(e,n)
        r = np.hypot(x,y)
        keep = r<136
        x,y,r,valid,factor,image = [a[keep] for a in (x,y,r,valid,factor,image)]
        distance = float(obj['distance_mpc'])
        unit = distance*1000*np.deg2rad(1/3600)
        p = maps/f'VLA-ANGST_HI_{name}-{suffix}-Mom0.fits.gz'
        rec, = [a for a in read_csv(hi/'maps.csv') if a['file']==p.name]
        assert sha256(p.read_bytes()).hexdigest()==rec['sha256']
        gasmap,gh = fits.getdata(p,header=True)
        gasmap = gasmap[0,0]
        iy,ix = np.where(np.isfinite(gasmap))
        ang = WCS(gh,naxis=2).pixel_to_world(ix,iy).transform_to(center.skyoffset_frame())
        gx,gy = rotate(ang.lon.arcsec,ang.lat.arcsec)
        cal, = [a for a in read_csv(hi/'calibration.csv') if a['name']==name and a['weighting']==gas_weighting]
        gm = gasmap[iy,ix].astype(float)*float(cal['pixel_area_arcsec2'])/float(cal['beam_area_arcsec2'])
        gm *= 235600*distance**2*1.33/1000
        total, = [a for a in read_csv(gas/'masses.csv') if a['name']==name and a['image']==gas_weighting]
        np.testing.assert_allclose(gm.sum(),float(total['HI_He_msun']),rtol=1e-10)
        if gas_weighting=="robust":
            # Only the robust DDO 190 image contains negative H I flux.
            # Keep the measured integrated flux and redistribute the deficit
            # in proportion to the positive part of the image.
            signed = gm.sum()
            nonnegative = np.maximum(gm,0.)
            np.testing.assert_allclose(nonnegative.sum(),1.33*float(total['positive_HI']),rtol=1e-10)
            assert signed>0
            gm = nonnegative*(signed/nonnegative.sum())
            np.testing.assert_allclose(gm.sum(),signed,rtol=1.e-12)
        assert gm.min()>=0
        configs = {'base':(192,8),'wide':(288,8),'fine':(384,4)}
        ncell,dx = configs[mode]
        cases = [(.5,0),(.7,0)]
        if mode=='base' and export:
            cases += [(.5,-1),(.5,1)]
        for ml,shift in cases:
            flux = image.astype(float)-level-shift*mad
            m = np.zeros_like(flux)
            # Pool the final four annuli only if a sky shift makes an
            # individual outer bin nonpositive. Preserve the signed total.
            pooled = False
            outer_sum = 0.
            for outer in range(8,137,8):
                sel = (r>=outer-8)&(r<outer)
                vals = np.where(valid[sel],flux[sel],np.median(flux[sel&valid]))*factor[sel]
                pos = np.maximum(vals,0)
                if outer>104:
                    outer_sum += vals.sum()
                    pooled |= bool(vals.sum()<=0)
                else:
                    assert vals.sum()>0
                if vals.sum()>0:
                    m[sel] = pos*(vals.sum()/pos.sum())
                if outer==136 and pooled:
                    assert outer_sum>0
                    m[r>=104] *= outer_sum/m[r>=104].sum()
                if outer in (40,72,104,136):
                    ref, = [a for a in read_csv(star/'stars.csv') if a['name']==name and
                            (a['iso'],a['thickness'],int(a['arcsec']))==(iso,thickness,outer)]
                    np.testing.assert_allclose(m.sum(),float(ref['median_fill'])-shift*float(ref['sky_shift']),rtol=1e-9)
            m *= ml/.5
            print(name,mode,ml,shift,m.sum(),gm.sum(),max(abs(gx)),max(abs(gy)),flush=True)
            layers = [] if planes is not None else None
            bar,q = field_solver([(gx,gy,gm,.1),(x,y,m,.2)],ncell,dx,unit,layers)
            if planes is not None:
                planes[f'{iso}_{thickness}_{name}_{ml}_{shift}'] = np.stack(layers)
            mass,r200,c = halo_parameters(m.sum(),0.,0.)
            kpc = radii*unit
            halo = dm_v2(kpc,mass,r200,c)*1e16/(kpc*M_PER_KPC)
            nfw = bar+halo[:,None]
            bank[f'{name}_{ml}_{shift}'] = np.stack([bar,q,nfw])
            speeds = []
            for field in (bar,q,nfw):
                assert np.all(field.mean(axis=1)>0)
                speeds.append(np.sqrt(field.mean(axis=1)*kpc*M_PER_KPC*1e-16))
            for j,rad in enumerate(radii):
                rows.append(dict(name=name,mesh=mode,ml=ml,sky=shift,arcsec=rad,kpc=kpc[j],pooled=int(pooled),
                    stars=m.sum(),gas=gm.sum(),m200=mass,c200=c,bar=bar[j].mean(),qumond=q[j].mean(),
                    nfw=nfw[j].mean(),vbar=speeds[0][j],vq=speeds[1][j],vnfw=speeds[2][j],
                    dv=speeds[1][j]-speeds[2][j],q_std=q[j].std(),bar_std=bar[j].std()))
    assert len(rows)==6*len(cases)
    if export:
        write_csv(Path('fields.csv'),rows)
        np.savez('rays.npz',phi=phi,radii=radii,**bank)
    return rows,bank


if __name__=='__main__':
    assert __debug__
    measure(*map(Path,sys.argv[1:4]),sys.argv[4])
