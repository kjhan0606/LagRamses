"""Continuous stellar normalization test using a vertical Fourier sum."""
import sys
from pathlib import Path
import numpy as np
from astropy.wcs import WCS
from things_grav import run,ROOT,read_image,read_csv,write_csv,project,selftest
from angst_field import G,M_PER_KPC,rays,points,map_coordinates

def interval(a,b):
    # Each opposing ratio bound is affine after cross multiplication.
    f = 10**.05
    def constraints(x):
        left,right = x
        assert x.min()>0
        return np.stack([left-f*right,right-f*left]).ravel()
    u,v = constraints(a),constraints(b)
    low,high = 0.,1.
    for intercept,slope in zip(u,v-u):
        if slope>0:
            high = min(high,-intercept/slope)
        elif slope<0:
            low = max(low,-intercept/slope)
        elif intercept>0:
            return None
    if low<=high:
        return .5+.2*low,.5+.2*high


def component(src,height,n,dx,kpc):
    x,y,m = src
    uv = np.array([x,y])/dx+n/2-.5
    i,j = np.floor(uv).astype(int)
    assert min(i.min(),j.min())>=0 and max(i.max(),j.max())<n-1
    a,b = uv-[i,j]
    plane = np.zeros((n,n))
    for u,wx in enumerate([1-a,a]):
        for v,wy in enumerate([1-b,b]):
            np.add.at(plane,(i+u,j+v),m*wx*wy)
    np.testing.assert_allclose(plane.sum(),m.sum())
    # Separable exponential layer. Evaluate the inverse z transform at the
    # upper midplane cell, equal by reflection to the lower midplane cell.
    z = abs(np.arange(n)+.5-n/2)-.5
    step = dx*kpc/height
    frac = np.exp(-z*step)*(-.5*np.expm1(-step))
    weights = np.fft.rfft(np.roll(frac,-n//2)).real/n
    weights[1:-1] *= 2
    c = np.cos(2*np.pi*np.arange(n)/n)
    base = c[:,None]+c[None,:n//2+1]-3
    kernel = np.zeros_like(base)
    for l,w in enumerate(weights):
        den = base+c[l]
        if l==0:
            den[0,0] = np.inf
        kernel += w/den
    pot = np.fft.irfft2(np.fft.rfft2(plane)*kernel)*(2*np.pi*G*1e16/M_PER_KPC/kpc**2/dx)
    def diff(axis):
        return (8*(np.roll(pot,1,axis)-np.roll(pot,-1,axis))
                -np.roll(pot,2,axis)+np.roll(pot,-2,axis))/(12*dx)
    return np.stack([diff(0),diff(1)])


def collect(iso,t,center,kpc,rotate,sky,src):
    if (iso,t)!=('1_25p5',.2):
        return
    hi,stars = src
    molecules = {}
    for kind in ('none','broad','strict'):
        if kind!='none':
            rec, = [a for a in products if a['mask']==kind]
            f = f'group.uid___A001_X2fb_X27c.lp_schinner.ngc3351_12m7mtp_co21_{kind}_mom0.fits'
            im,h = read_image(co,dict(file=f,sha256=rec['sha256']))
            w = WCS(h).celestial
            ok = np.isfinite(im)&(im>0)
            x,y = rotate(*project(w,center,ok))
            m = im[ok].astype(float)*abs(np.linalg.det(w.pixel_scale_matrix))*(3600*kpc*1000)**2*4.35/.65
            np.testing.assert_allclose(m.sum(),float(rec['mass_positive']),rtol=1e-10)
            molecules[kind] = x,y,m
    for job,n,dx in [(1764225,320,4),(1764226,480,4),(1764227,640,2)]:
        path = Path('provenance/results')/f'tfield3351_{job}'
        bends = read_csv(path/'bends.csv')
        bank = np.load(path/'forces.npz',allow_pickle=False)
        star = component(stars,.30,n,dx,kpc)
        atomic = component(hi,.15,n,dx,kpc)
        xy = (np.arange(n)+.5-n/2)*dx
        r2 = xy[:,None]**2+xy[None,:]**2
        for kind in ('none','broad','strict'):
            gasfield = atomic if kind=='none' else atomic+component(molecules[kind],.10,n,dx,kpc)
            fields = [gasfield+ml*star for ml in (.5,.7)]
            raw = [bank[f'{kind}_{ml}'][0] for ml in (.5,.7)]
            for plane,b in zip(fields,raw):
                xyforce = np.stack([map_coordinates(a,points/dx+n/2-.5,order=1) for a in plane])
                np.testing.assert_allclose(-(xyforce*rays[:,None,:]).sum(axis=0),b,atol=1e-10,rtol=1e-10)
            for width in ('raw','point',4,8,16):
                if width=='raw':
                    ctr = np.zeros((2,2))
                elif width=='point':
                    ctr = np.array([f[:,n//2-1:n//2+1,n//2-1:n//2+1].mean(axis=(1,2)) for f in fields])
                else:
                    weight = np.exp(-.5*r2/width**2)
                    ctr = np.array([(f*weight).sum(axis=(1,2))/weight.sum() for f in fields])
                for pa in (15.,22.5):
                    mask = np.floor(np.round(((sky-pa+180)%360-180)/15+.5,10))==0
                    def pair(b,d):
                        x = b+d@rays
                        return np.stack([x[:,mask],np.roll(x,180,axis=1)[:,mask]])
                    pairs = [pair(b,d) for b,d in zip(raw,ctr)]
                    worst = [abs(np.log10(l/o)).max() for l,o in pairs]
                    if width in ('point','raw'):
                        col = 'central_dex' if width=='point' else 'raw_dex'
                        expected = [float(a[col]) for a in bends if a['kind']==kind and float(a['pa'])==pa]
                        np.testing.assert_allclose(worst,expected,atol=1e-10)
                    bounds = interval(*pairs)
                    lo,hi_bound = bounds or ('','')
                    rows.append(dict(n=n,kind=kind,pa=pa,sigma=width,lo=lo,hi=hi_bound,
                                     dex05=worst[0],dex07=worst[1],x05=ctr[0,0],y05=ctr[0,1],
                                     x07=ctr[1,0],y07=ctr[1,1]))


if __name__ == '__main__':
    assert __debug__
    selftest()
    images,gas,co = map(Path,sys.argv[1:4])
    source = ROOT/'tco3351_1764207'
    products = read_csv(source/'maps.csv')
    rows = []
    run(images,gas,ROOT/'things_light_1764163',2,target='NGC 3351',collect=collect)
    assert len(rows)==90
    write_csv(Path('intervals.csv'),rows)
