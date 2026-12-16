"""Test detected CO at the two preselected NGC 3351 wedges."""
from pathlib import Path
from hashlib import sha256
from itertools import product
import sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from things_grav import ROOT,read_csv,write_csv,run,selftest,forces,feasible,project

assert __debug__
selftest()
images,gas,co = map(Path,sys.argv[1:])
light = ROOT/'things_light_1764163'
previous = [r for r in read_csv(ROOT/'things_joint_1764168/ranges.csv')
            if r['name']=='NGC 3351' and r['both_lo']]
assert {float(r['pa']) for r in previous}=={15.,22.5} and len(previous)==2
control = {}
for dx,num in [(4,1764164),(2,1764165)]:
    for a in read_csv(ROOT/f'things_grav_{num}/details.csv'):
        if a['name']=='NGC 3351' and a['bins']=='24' and float(a['pa']) in (15.,22.5):
            control[dx,a['iso'],float(a['t']),float(a['eps']),float(a['pa'])] = a
assert len(control)==64
hashes = {'broad':'4da8ade899be0fd2742ec5b6a8fea5b48a62b5a1cc57e040b64a0bdd5be294cc',
          'strict':'e7754bc6be152d02c4596585a926521a1796db0e3ac6a5ba76b1d40db572e496'}
manifest,coverage,results,summary = [],[],[],[]
products = {}
for kind,digest in hashes.items():
    p = co/f'group.uid___A001_X2fb_X27c.lp_schinner.ngc3351_12m7mtp_co21_{kind}_mom0.fits'
    assert sha256(p.read_bytes()).hexdigest()==digest
    plane,h = fits.getdata(p,header=True)
    assert plane.shape==(1,1,418,431) and h['OBJECT']=='NGC_3351' and h['BUNIT']=='K.km.s-1'
    products[kind] = (plane.squeeze().astype(float),WCS(h).celestial,h)


def collect(iso,t,center,kpc,rotate,sky,src):
    co_src = []
    for kind,(image,w,h) in products.items():
        finite = np.isfinite(image)
        good = finite&(image>0)
        area = abs(np.linalg.det(w.pixel_scale_matrix))*(3600*kpc*1000)**2
        mass = image[good]*area*4.35/.65
        x,y = rotate(*project(w,center,good))
        co_src.append((x,y,mass))
        if iso=='1_25p5' and t==.2:
            manifest.append(dict(mask=kind,sha256=hashes[kind],area_pc2=area,
                                 fwhm_arcsec=h['BMAJ']*3600,finite=finite.sum(),positive=good.sum(),
                                 mass_positive=mass.sum(),mass_signed=image[finite].sum()*area*4.35/.65))
        # Sample a complete sky grid extending beyond the image before clipping.
        x0,y0 = [int(round(float(a))) for a in w.world_to_pixel(center)]
        n = int(np.ceil(120/(3600*np.linalg.svd(w.pixel_scale_matrix,compute_uv=False).min())))
        iy,ix = np.mgrid[y0-n:y0+n+1,x0-n:x0+n+1]
        pos = w.pixel_to_world(ix,iy).transform_to(center.skyoffset_frame())
        e,v = pos.lon.arcsec,pos.lat.arcsec
        rho = np.hypot(*rotate(e,v))
        assert min(rho[0].min(),rho[-1].min(),rho[:,0].min(),rho[:,-1].min())>108
        theta = np.rad2deg(np.arctan2(e,v))
        inside = (iy>=0)&(ix>=0)&(iy<image.shape[0])&(ix<image.shape[1])
        for pa,radius,side in product((15.,22.5),(40,72,104),(0,180)):
            delta = (theta-pa-side+180)%360-180
            take = (rho>=radius-4)&(rho<radius+4)&(delta>=-7.5)&(delta<7.5)
            a = take&inside
            pixels = image[iy[a],ix[a]]
            coverage.append(dict(iso=iso,t=t,mask=kind,pa=pa,side=side,radius=radius,
                                 footprint=a.sum()/take.sum(),finite=np.isfinite(pixels).sum()/take.sum(),
                                 positive=(np.isfinite(pixels)&(pixels>0)).sum()/take.sum()))
    for dx,eps in product((4,2),(8.,16.)):
        fields = forces([(x,y,m/kpc**2) for x,y,m in src+co_src],dx,eps)
        for pa in (15.,22.5):
            ref = control[dx,iso,t,eps,pa]
            select = np.floor(np.round(((sky-pa+180)%360-180)/15+.5,10))==0
            assert select.any()
            for kind,scale in [('none',0.)]+list(product(hashes,(.5,1.,2.))):
                case = dict(pa=pa,iso=iso,t=t,dx=dx,eps=eps,mask=kind,scale=scale)
                for tag,(hi,stars,broad,strict) in zip(('raw','central'),fields):
                    mol = (strict if kind=='strict' else broad)*scale
                    a = (hi+mol)[...,None]+stars[...,None]*[.5,.7]
                    left,right = a[:,select],np.roll(a,180,axis=1)[:,select]
                    f = feasible(left,right)
                    case[tag+'_lo'],case[tag+'_hi'] = f if f else ('','')
                    if kind=='none':
                        assert int(ref[tag])==int(f is not None)
                        np.testing.assert_allclose(f,[float(ref[tag+'_lo']),float(ref[tag+'_hi'])],atol=1e-10)
                    assert min(left.min(),right.min())>0
                    case[tag+'_worst'] = abs(np.log10(left/right)).max()
                results.append(case)


run(images,gas,light,2,target='NGC 3351',collect=collect)
assert len(results)==448 and len(coverage)==192 and len(manifest)==2
for pa,kind,scale in sorted({(a['pa'],a['mask'],a['scale']) for a in results}):
    subset = [a for a in results if (a['pa'],a['mask'],a['scale'])==(pa,kind,scale)]
    assert len(subset)==32
    lo = max(float(a[tag+'_lo'] or 1.) for a in subset for tag in ('raw','central'))
    hi = min(float(a[tag+'_hi'] or 0.) for a in subset for tag in ('raw','central'))
    summary.append(dict(pa=pa,mask=kind,scale=scale,lo=lo if lo<=hi else '',hi=hi if lo<=hi else '',
                        raw_max=max(a['raw_worst'] for a in subset),
                        central_max=max(a['central_worst'] for a in subset)))
for filename,tab in [('summary',summary),('details',results),('maps',manifest),('coverage',coverage)]:
    write_csv(Path(filename+'.csv'),tab)
