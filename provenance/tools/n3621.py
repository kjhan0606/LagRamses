"""NGC 3621 exploratory Newtonian field, fixed angular smoothing, no kinematics."""
from pathlib import Path
import sys
from itertools import product
import numpy as np
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates
from astropy.io import fits
from astropy.wcs import WCS
from lvhis_na import read,save,position
from n13bounds import optimum

src = Path('provenance/results')
def rows(name):
    return [r for r in read(src/name) if r['id']=='31']
lv, = rows('lvhis_1759922/screen.csv')
geom, = rows('lvhis_outer_1760979/screen.csv')
common, = rows('lvhis_origins_1761157/common.csv')
mids = np.array(common['mids'].split(),int)
r = mids[:,None]+int(geom['spacing'])*np.array([-1,0,1])
assert r.shape==(5,3) and r.max()==984
inc,pa = np.deg2rad([float(lv['inc_deg']),float(geom['pa'])])
c = np.cos(inc)
angles = np.arange(-5,6)*np.pi/32
unit = np.column_stack([np.cos(angles),np.sin(angles)])
rays = np.stack([unit,-unit])
sites = r[:,:,None,None,None]*rays
arc = np.deg2rad(1/3600)
G = 6.67430e-11*1.98847e30/(3.085677581491367e16**2)
def xy(e,n):
    return np.array([np.sin(pa)*e+np.cos(pa)*n,(np.cos(pa)*e-np.sin(pa)*n)/c])
def field(coords,mass,step,eps):
    half = int(np.ceil(max(np.abs(coords).max(),r.max())/step))+3
    assert half<1500
    grid = np.zeros((2*half+1,)*2)
    u = coords/step+half
    ij = np.floor(u).astype(int)
    dx,dy = u-ij
    for i,j in product(range(2),repeat=2):
        np.add.at(grid,(ij[0]+i,ij[1]+j),mass*abs(1-i-dx)*abs(1-j-dy))
    np.testing.assert_allclose(grid.sum(),mass.sum())
    span = half+int(np.ceil(r.max()/step))+2
    a = np.arange(-span,span+1)*step
    den = (a[:,None]**2+a[None,:]**2+eps**2)**-1.5
    out,central = [],[]
    for kernel in (a[:,None]*den,a[None,:]*den):
        result = fftconvolve(grid,kernel,mode='same')
        central.append(result[half,half])
        out.append(map_coordinates(result,np.moveaxis(sites,-1,0)/step+half,order=1))
    return G*np.sum(np.stack(out,axis=-1)*rays,axis=-1),G*np.array(central)

def stellar(origin,method,sky,eps,return_weights=False):
    table = [v for v in profiles if int(v['origin'])==origin]
    radii = np.array([float(v['r_mid']) for v in table])
    counts = np.array([float(v['pixels']) for v in table])
    np.testing.assert_array_equal(radii,np.arange(4,984,8))
    bright = np.array([float(v[method]) for v in table])
    s, = [v for v in totals if int(v['origin'])==origin]
    # Keep the pixel-count-weighted luminosity and its coherent sky shift.
    area = float(s[method])/(counts@bright)/(1e6*arc)**2
    m = bright*counts*area
    m += sky*float(s['sky_'+method])/(1e6*arc)**2*counts/counts.sum()
    total = m.sum()
    assert total>0
    # Transfer negative annular mass to adjacent inner bins without creating mass.
    for i in range(len(m)-1,0,-1):
        if m[i]<0:
            m[i-1]+=m[i]
            m[i]=0
    assert m.min()>=0
    np.testing.assert_allclose(m.sum(),total)
    if return_weights:
        return radii,m
    t = (np.arange(2048)+.5)*np.pi/1024
    x = radii[:,None]*np.cos(t)
    y = radii[:,None]*np.sin(t)
    v = []
    for radius in r.flat:
        dx = radius-x
        v.append(G*(m@(dx/(dx*dx+y*y+eps**2)**1.5).mean(1)))
    return np.array(v).reshape(r.shape)[:,:,None,None]

test,zero = field(np.zeros((2,1)),np.ones(1),4,16)
np.testing.assert_allclose(test,np.broadcast_to((G*r/(r*r+16**2)**1.5)[:,:,None,None],test.shape),rtol=.001,atol=0)
np.testing.assert_allclose(zero,0,atol=1e-23)
profiles = rows('lvhis_light_1761248/profiles.csv')
totals = rows('lvhis_light_1761248/summary.csv')
if __name__=='__main__':
    with np.load(src/'lvhis_flux_1761199/gas31.npz') as f:
        i,j,flux = f['x'],f['y'],f['flux_jykms']
    hdr = fits.getheader(Path(sys.argv[1])/'LVHIS031.na.mom0.fits')
    w = WCS(hdr).celestial
    o = position(lv)
    results,fields = [],{}
    for step,sub in [(8,3),(4,6)]:
        off = (np.arange(sub)+.5)/sub-.5
        du,dv = np.meshgrid(off,off)
        sky = w.pixel_to_world(i[:,None]+du.ravel(),j[:,None]+dv.ravel()).transform_to(o.skyoffset_frame())
        coords = xy(sky.lon.arcsec.ravel(),sky.lat.arcsec.ravel())
        mass = np.repeat(flux*235600*1.33/(1e6*arc)**2/sub**2,sub**2)
        for s in [dict(lo=0,east=0,north=0)]+rows('lvhis_w1_1761130/symmetry.csv'):
            k = int(s['lo'])
            centre = xy(int(s['east']),int(s['north']))
            for eps in (16,32):
                gas,central = field(coords-centre[:,None],mass,step,eps)
                tag = f'g{step}_{k}_{eps}'
                fields[tag] = gas
                fields['centre_'+tag] = central
                with np.load(src/'n3621_1761264/fields.npz') as prior:
                    np.testing.assert_array_equal(prior[tag],gas)
                for method,shift in product(['median','clipped'],[-1,0,1]):
                    star = stellar(k,method,shift,eps)
                    fields[f's{k}_{eps}_{method}_{shift}'] = star
                    for ml in (.5,.7):
                        for mid,g in zip(mids,gas+ml*star,strict=True):
                            assert g.min()>0
                            raw = np.abs(np.log10(g[:,0]/g[:,1])).max()
                            best = optimum(g,unit)[0]
                            subtracted = g - rays@central
                            assert subtracted.min()>0
                            relative = np.abs(np.log10(subtracted[:,0]/subtracted[:,1])).max()
                            assert abs(optimum(subtracted,unit)[0]-best)<1e-6
                            assert best<=raw+1e-7
                            results.append(dict(step=step,origin=k,soft=eps,method=method,
                                sky=shift,ml=ml,mid=mid,raw=raw,free=best,relative=relative))
    assert len(results)==960
    save('trials.csv',results)
    np.savez_compressed('fields.npz',r=r,rays=rays,**fields)
    limits = []
    for step,mid in product([8,4],mids):
        subset = [v for v in results if v['step']==step and v['mid']==mid]
        assert len(subset)==96
        limits.append(dict(step=step,mid=mid,**{f'{k}_{func.__name__}':func(x[k] for x in subset)
                           for k in ['raw','free','relative'] for func in [min,max]}))
    save('limits.csv',limits)
    for x in limits:
        sub = [v for v in results if v['step']==x['step'] and v['mid']==x['mid']]
        print(x['step'],x['mid'],*[sum(v[k]<=.05 for v in sub) for k in ['raw','free','relative']])
