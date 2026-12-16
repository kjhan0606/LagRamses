"""Isolated softened Newtonian fields on the registered THINGS apertures."""
from pathlib import Path
from hashlib import sha256
from itertools import product
import sys
import numpy as np
from scipy.stats import binned_statistic
from scipy.fft import rfft2,irfft2,next_fast_len
from scipy.ndimage import map_coordinates
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from vla_angst_metadata import read_csv,write_csv,ROOT
from vla_angst_light import ISOPHOTES

G = 4.30091727003628e-6*1e16/3.0856775814913673e19
phi = np.deg2rad(np.arange(360))
unit = np.stack([np.cos(phi),np.sin(phi)])
points = unit[:,None,:]*np.array([40,72,104])[None,:,None]
limit = 10**.05


def feasible(left,right):
    # Columns correspond to M/L = 0.5 and 0.7. Intersect linear inequalities.
    lo,hi = 0.,1.
    for vals in (left,right,limit*left-right,limit*right-left):
        a,b = vals.reshape(-1,2).T
        slope = b-a
        if np.any((slope==0)&(a<0)):
            return None
        pos,neg = slope>0,slope<0
        if pos.any():
            lo = max(lo,(-a[pos]/slope[pos]).max())
        if neg.any():
            hi = min(hi,(-a[neg]/slope[neg]).min())
    if lo>hi:
        return None
    t = (lo+hi)/2
    a,b = [v@np.array([1-t,t]) for v in (left,right)]
    if min(a.min(),b.min())<=0:
        return None
    assert abs(np.log10(a/b)).max()<=.05+1e-11
    return .5+.2*lo,.5+.2*hi


assert feasible(np.array([[.8,1.2]]),np.ones((1,2))) is not None
assert feasible(np.array([[.8,1.2],[.5,.9]]),np.ones((2,2))) is None
assert feasible(-np.ones((1,2)),-np.ones((1,2))) is None

def read_image(root,info):
    p = root/info['file']
    assert sha256(p.read_bytes()).hexdigest()==info['sha256']
    im,h = fits.getdata(p,header=True)
    return im.squeeze(),h


def project(w,center,where):
    iy,ix = np.where(where)
    e,n = np.empty(len(ix)),np.empty(len(ix))
    for i in range(0,len(ix),250000):
        s = slice(i,i+250000)
        a = w.pixel_to_world(ix[s],iy[s]).transform_to(center.skyoffset_frame())
        e[s],n[s] = a.lon.arcsec,a.lat.arcsec
    return e,n


def deposit(x,y,m,n,dx):
    a,b = x/dx+n//2,y/dx+n//2
    i,j = np.floor(a).astype(int),np.floor(b).astype(int)
    assert min(i.min(),j.min())>=0 and max(i.max(),j.max())<n-1
    img = np.zeros(n*n)
    for u,wu in enumerate((1-(a-i),a-i)):
        for v,wv in enumerate((1-(b-j),b-j)):
            img += np.bincount((i+u)*n+j+v,weights=m*wu*wv,minlength=n*n)
    np.testing.assert_allclose(img.sum(),m.sum(),rtol=1e-10)
    return rfft2(img.reshape(n,n))


def forces(sources,dx,eps):
    # The sampled force needs separations out to source extent plus 104 arcsec.
    edge = max(max(abs(x).max(),abs(y).max()) for x,y,m in sources)
    n = 2*next_fast_len(int(np.ceil((edge+104)/dx))+4)
    assert n<=5000
    mass = [deposit(x,y,m,n,dx) for x,y,m in sources]
    d = np.fft.fftfreq(n)*n*dx
    kernel = -G*(d[:,None]**2+d[None,:]**2+eps**2)**(-1.5)
    uv = points/dx+n//2
    acc,ctr = [],[]
    for axis in (d[:,None],d[None,:]):
        k = rfft2(kernel*axis)
        vals,centres = [],[]
        for spectrum in mass:
            f = irfft2(spectrum*k,s=(n,n))
            vals.append(map_coordinates(f,uv,order=1))
            centres.append(f[n//2,n//2])
        acc.append(vals)
        ctr.append(centres)
    raw = -(np.array(acc)*unit[:,None,None,:]).sum(axis=0)
    return raw,raw+(np.array(ctr).T@unit)[:,None,:]


def selftest():
    for dx in (2.,4.):
        raw,central = forces([(np.array([0.]),np.array([0.]),np.array([1e9]))],dx,8.)
        r = np.array([40,72,104])
        target = G*1e9*r/(r*r+64.)**1.5
        np.testing.assert_allclose(raw[0,:,0],target,rtol=1e-10)
        np.testing.assert_allclose(raw,central,atol=1e-12)
        np.testing.assert_allclose(raw[:,:,:180],raw[:,:,180:],atol=1e-12)

        raw,central = forces([(np.array([12.]),np.array([-16.]),np.array([1e9]))],dx,8.)
        offset = np.array([12.,-16.])
        rel = offset[:,None,None]-points[:,:,::90]
        acc = G*1e9*rel/(np.sum(rel**2,axis=0)+64)**1.5
        origin = G*1e9*offset/(offset@offset+64)**1.5
        for field,vec in [(raw,acc),(central,acc-origin[:,None,None])]:
            expected = -(vec*unit[:,None,::90]).sum(axis=0)
            np.testing.assert_allclose(field[0,:,::90],expected,rtol=1e-10,atol=1e-12)


def run(images,gas,light,dx,*,target=None,collect=None):
    hi = ROOT/'things_hi_1764139'
    meta = ROOT/'things_meta_1764128'
    cat = {a['object']:a for a in read_csv(meta/'geometry.csv')}
    backgrounds = {a['object']:a for a in read_csv(ROOT/'things_sky/sky.csv')}
    distances = {a['name']:float(a['distance_mpc']) for a in read_csv(meta/'screen.csv')}
    manifest = read_csv(light/'manifest.csv')
    pairs = read_csv(light/'pairs.csv')
    results,counts,sources = [],[],[]
    for obj in read_csv(light/'summary.csv'):
        name,label = obj['name'],obj['stellar']
        if target is not None and name!=target:
            continue
        eligible = [a for a in pairs if a['name']==name and a['lit']=='1' and float(a['joint'])>=.5]
        assert len(eligible)==int(obj['n50'])
        if not eligible:
            counts.append(dict(name=name,pairs=0,trials=0,raw=0,central=0,both=0))
            continue
        print(name,flush=True)
        d = distances[name]
        kpc = d*1000*np.deg2rad(1/3600)
        geom = cat[label]
        center = SkyCoord(float(geom['ra']),float(geom['dec']),unit='deg')
        gasrow, = [p for p in read_csv(hi/'maps.csv') if p['name']==name and p['mode']=='NA']
        image,header = read_image(gas,gasrow)
        w = WCS(header).celestial
        good = np.isfinite(image)&(image>0)
        ge,gn = project(w,center,good)
        area = abs(np.linalg.det(w.pixel_scale_matrix))*3600**2
        beam = np.pi*float(gasrow['major'])*float(gasrow['minor'])/(4*np.log(2))
        gm = image[good].astype(float)*area/beam/1000*235600*d*d*1.33
        phot,mask = [a for a in manifest if a['name']==name]
        assert phot['file'].endswith('.phot.1.fits') and mask['file'].endswith('.1.final_mask.fits')
        im,h = read_image(images,phot)
        flags,_ = read_image(images,mask)
        w = WCS(h).celestial
        area = abs(np.linalg.det(w.pixel_scale_matrix))*np.deg2rad(1)**2
        scale = area*1e6/3631*10**(.4*6.02)*(d*1e5)**2
        select = np.ones(im.shape,bool)
        e,n = project(w,center,select)
        ok = (np.isfinite(im)&(flags==0)).ravel()
        brightness = im.ravel().astype(float)-float(backgrounds[label]['sky1'])
        outer = max(136.,float(geom['sma1_26p5']))
        region = np.hypot(e,n)<outer
        e,n,ok,brightness = [a[region] for a in (e,n,ok,brightness)]
        for iso,t in product(ISOPHOTES,(0.,.2)):
            pa = np.deg2rad(float(geom['pa'+iso]))
            q = np.sqrt(((1-float(geom['ellip'+iso]))**2-t*t)/(1-t*t))
            def rotate(e,n):
                return e*np.sin(pa)+n*np.cos(pa),(e*np.cos(pa)-n*np.sin(pa))/q
            gx,gy = rotate(ge,gn)
            x,y = rotate(e,n)
            r = np.hypot(x,y)
            take = r<outer
            x,y,r,valid,b = [a[take] for a in (x,y,r,ok,brightness)]
            bins = (r//8).astype(int)
            edges = np.arange(bins.max()+2)-.5
            profile = binned_statistic(bins[valid],b[valid],statistic='median',bins=edges).statistic
            known = np.flatnonzero(np.isfinite(profile))
            assert len(known)>0
            values = np.where(valid,b,np.interp(bins,known,profile[known]))
            signed = np.bincount(bins,weights=values)
            pos = np.maximum(values,0.)
            sums = np.bincount(bins,weights=pos)
            sm = scale*pos*np.divide(np.maximum(signed,0),sums,out=np.zeros_like(sums),where=sums>0)[bins]
            sources.append(dict(name=name,iso=iso,t=t,gas=gm.sum(),unit_stars=sm.sum(),outer=outer,
                                coverage=valid.mean(),missing=len(profile)-len(known),nonpositive=(signed<=0).sum()))
            sky = np.rad2deg(pa+np.arctan2(q*np.sin(phi),np.cos(phi)))
            if collect is not None:
                collect(iso,t,center,kpc,rotate,sky,[(gx,gy,gm),(x,y,sm)])
                continue
            for eps in (8.,16.):
                fields = forces([(gx,gy,gm/kpc**2),(x,y,sm/kpc**2)],dx,eps)
                for p in eligible:
                    delta = (sky-float(p['pa'])+180)%360-180
                    mask = np.floor(np.round(delta*int(p['bins'])/360+.5,10))==0
                    assert mask.any()
                    case = dict(name=name,iso=iso,t=t,eps=eps,bins=p['bins'],phase=p['phase'],pa=p['pa'],
                                joint=p['joint'],projection=p['min_projection'])
                    for tag,(gh,st) in zip(('raw','central'),fields):
                        a = gh[...,None]+st[...,None]*[.5,.7]
                        interval = feasible(a[:,mask],np.roll(a,180,axis=1)[:,mask])
                        case[tag] = int(interval is not None)
                        case[tag+'_lo'],case[tag+'_hi'] = interval if interval else ('','')
                    results.append(case)
        if collect is not None:
            continue
        subset = [v for v in results if v['name']==name]
        assert len(subset)==len(eligible)*16
        counts.append(dict(name=name,pairs=len(eligible),trials=len(subset),raw=sum(v['raw'] for v in subset),
                           central=sum(v['central'] for v in subset),
                           both=sum(v['raw'] and v['central'] and max(v['raw_lo'],v['central_lo'])<=min(v['raw_hi'],v['central_hi']) for v in subset)))
    write_csv(Path('sources.csv'),sources)
    if collect is not None:
        return
    write_csv(Path('details.csv'),results)
    write_csv(Path('summary.csv'),counts)


if __name__=='__main__':
    assert __debug__
    selftest()
    run(*map(Path,sys.argv[1:4]),float(sys.argv[4]))
