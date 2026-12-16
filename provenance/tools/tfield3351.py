"""Fixed NGC 3351 disc fields conditional on the PHANGS footprint."""
import sys
from pathlib import Path
import numpy as np
from astropy.wcs import WCS
from things_grav import run,ROOT,read_image,read_csv,write_csv,project,selftest
from angst_field import solve,radii,halo_parameters,dm_v2,M_PER_KPC

assert __debug__
selftest()
images,gas,co = map(Path,sys.argv[1:4])
mode = sys.argv[4]
source = ROOT/'tco3351_1764207'
products = read_csv(source/'maps.csv')
bank,rings,bends = {},[],[]


def collect(iso,t,center,kpc,rotate,sky,src):
    if (iso,t)!=('1_25p5',.2):
        return
    hi,stars = src
    edge = max(max(abs(x).max(),abs(y).max()) for x,y,m in src)
    # Match box length for the factor-two resolution test. Never clip H I.
    dx = max(4,2*int(np.ceil((edge+12)/316)))
    n = {'base':320,'fine':640,'wide':480}[mode]
    if mode=='fine':
        dx //= 2
    print('Grid',mode,n,dx,edge,flush=True)
    assert edge+dx < n*dx/2
    for kind in ('none','broad','strict'):
        mole = []
        if kind!='none':
            rec, = [a for a in products if a['mask']==kind]
            f = f'group.uid___A001_X2fb_X27c.lp_schinner.ngc3351_12m7mtp_co21_{kind}_mom0.fits'
            im,h = read_image(co,dict(file=f,sha256=rec['sha256']))
            w = WCS(h).celestial
            ok = np.isfinite(im)&(im>0)
            x,y = rotate(*project(w,center,ok))
            m = im[ok].astype(float)*abs(np.linalg.det(w.pixel_scale_matrix))*(3600*kpc*1000)**2*4.35/.65
            np.testing.assert_allclose(m.sum(),float(rec['mass_positive']),rtol=1e-10)
            mole = [(x,y,m,.10)]
        for ml in (.5,.7):
            print('Solve',kind,ml,flush=True)
            x,y,m = stars
            layers = []
            b,q = solve([(*hi,.15),(x,y,m*ml,.30)]+mole,n,dx,kpc,planes=layers)
            r = kpc*radii
            halo = halo_parameters(m.sum()*ml,0.,0.)
            model = b+(dm_v2(r,*halo)*1e16/(r*M_PER_KPC))[:,None]
            bank[f'{kind}_{ml}'] = np.stack([b,q,model])
            basic = dict(mode=mode,n=n,dx=dx,kind=kind,ml=ml,m200=halo[0],c=halo[2])
            for i,rad in enumerate(radii):
                means = np.mean([b[i],q[i],model[i]],axis=1)
                assert means.min()>0
                vb,vq,vh = np.sqrt(means*r[i]*M_PER_KPC*1e-16)
                rings.append(dict(**basic,arcsec=rad,kpc=r[i],gbar=means[0],gq=means[1],gh=means[2],
                                  vbar=vb,vq=vq,vh=vh,dv=vq-vh))
            for pa in (15.,22.5):
                mask = np.floor(np.round(((sky-pa+180)%360-180)/15+.5,10))==0
                def odd(a):
                    half = (a-np.roll(a,180,axis=1))/2
                    return np.mean((half[1]-.5*(half[0]+half[2]))[mask])
                np.testing.assert_allclose(odd(b),odd(model),atol=1e-12)
                from angst_field import rays
                ctr = np.mean(layers[0][:,layers[0].shape[1]//2-1:layers[0].shape[1]//2+1,
                                       layers[0].shape[2]//2-1:layers[0].shape[2]//2+1],axis=(1,2))
                central = b+ctr@rays
                np.testing.assert_allclose(odd(b),odd(central),atol=1e-12)
                def worst(a):
                    l,o = a[:,mask],np.roll(a,180,axis=1)[:,mask]
                    assert min(l.min(),o.min())>0
                    return abs(np.log10(l/o)).max()
                bends.append(dict(**basic,pa=pa,raw_dex=worst(b),central_dex=worst(central),
                                  q=odd(q),h=odd(model),diff=odd(q-model)))


run(images,gas,ROOT/'things_light_1764163',2,target='NGC 3351',collect=collect)
assert len(rings)==18 and len(bends)==12
write_csv(Path('rings.csv'),rings)
write_csv(Path('bends.csv'),bends)
np.savez('forces.npz',**bank)
