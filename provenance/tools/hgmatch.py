"""Exploratory matched radial accelerations in a softened planar disc."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import label
from astropy.io import fits
from astropy.constants import G,M_sun,pc
from lvhis_na import read,save,position,WCS

root = Path(sys.argv[1])
src = Path('provenance/results')
unit = np.column_stack([f(np.arange(-5,6)*np.pi/32) for f in (np.cos,np.sin)])
r = np.arange(40,137,16)
rays = np.stack([unit,-unit])
points = (r[:,None,None,None]*rays).reshape(-1,2)
scale = G.value*M_sun.value/pc.value**2/1e-10
light = 1e6/3631*10**(.4*6.02)/100

def field(x,y,m,eps):
    # Nearest-grid mass deposition, then direct isolated forces at exact rays.
    ij = np.rint(np.column_stack([x,y])).astype(int)
    lo = ij.min(0)
    shape = ij.max(0)-lo+1
    weight = np.bincount(np.ravel_multi_index((ij-lo).T,shape),weights=m)
    use = np.flatnonzero(weight)
    xy = np.array(np.unravel_index(use,shape)).T+lo
    w = weight[use]
    np.testing.assert_allclose(w.sum(),m.sum())
    def acc(p):
        d = xy-p
        return (w/(np.sum(d*d,axis=1)+eps**2)**1.5)@d*scale
    origin = acc(np.zeros(2))
    data = np.array([acc(p) for p in points]).reshape(len(r),2,11,2)
    return -np.sum((data-origin)*rays,axis=-1)

def interval(g,s):
    fac = 10**.05
    def terms(a):
        return np.concatenate([a,fac*a-a[:,::-1]]).ravel()
    b,d = terms(g),terms(s)
    if np.any((d==0)&(b<0)):
        return None
    lo = max(.5,np.max(-b[d>0]/d[d>0],initial=-np.inf))
    hi = min(.7,np.min(-b[d<0]/d[d<0],initial=np.inf))
    if lo>hi or (g+.5*(lo+hi)*s).min()<=0:
        return None
    assert contrast(g+.5*(lo+hi)*s)<=.050000001
    return lo,hi

def contrast(a):
    return np.max(abs(np.log10(a[:,0]/a[:,1]))) if a.min()>0 else np.inf

v = np.array([1.,-1.])[None,:,None]
assert interval(1-.6*v,v)[0]>.5 and interval(1-.9*v,v) is None
test = field(np.zeros(1),np.zeros(1),np.ones(1),8)
np.testing.assert_allclose(test[:,0,0],scale*r/(r*r+64)**1.5)
rows,summary,fields = [],[],{}
for phot in read(src/'hgphot_inputs/phot.csv'):
    name = phot['object']
    c = position(phot)
    gas, = [a for a in read(src/'hgunit_1762228/summary.csv') if a['name']==name]
    I,h = fits.getdata(root/'moment0'/(name+'-HR_mom0m.fits'),header=True)
    I = I.squeeze()
    ok = np.isfinite(I)&(I>0)
    comp,_ = label(ok)
    take = comp==np.bincount(comp[ok],weights=I[ok]).argmax()
    im,H = fits.getdata(root/'s4g'/(name+'.phot.1.fits'),header=True)
    mask = fits.getdata(root/'s4g'/(name+'.1.final_mask.fits'))
    def grid(hdr,sel,sip):
        w = WCS(hdr).celestial
        if not sip:
            w.sip = None
        y,x = np.where(sel)
        a = w.pixel_to_world(x,y).transform_to(c.skyoffset_frame())
        return a.lon.arcsec,a.lat.arcsec,w.proj_plane_pixel_area().value*3600**2
    X,Y,pix = grid(h,take,True)
    mass = I[take].astype(float)*pix*float(gas['sigma'])*1.36
    for mode,folder in [('sip','hgmask_1762207'),('tan','hgtan_1762213')]:
        sky, = [a for a in read(src/folder/'summary.csv') if a['name']==name]
        cx,cy = WCS(H).celestial.world_to_pixel(c)
        y,x = np.indices(im.shape)
        roi = (x-cx)**2+(y-cy)**2<260**2
        E,N,area = grid(H,roi,mode=='sip')
        for case in read(src/'hgphot_1762155/cases.csv'):
            if case['name']!=name:
                continue
            pa = np.deg2rad(float(case['pa']))
            def rotate(e,n):
                return e*np.sin(pa)+n*np.cos(pa),(e*np.cos(pa)-n*np.sin(pa))/float(case['q'])
            a,b = rotate(E,N)
            rad = np.hypot(a,b)
            cut = rad<176
            bins = (rad[cut]//4).astype(int)
            z = im[roi][cut].astype(float)-float(sky['sky'])
            valid = np.isfinite(z)&(mask[roi][cut]==0)
            profile = np.array([np.median(z[(bins==i)&valid]) for i in range(44)])
            assert np.isfinite(profile).all()
            flux = np.maximum(np.where(valid,z,profile[bins]),0)*area*light
            for eps in (8,16):
                g = field(*rotate(X,Y),mass,eps)
                s = field(a[cut],b[cut],flux,eps)
                tag = f"{name}_{mode}_{case['key']}_{case['thick']}_{eps}"
                fields[tag] = np.stack([g,s])
                for mid in ([72,88] if name=='NGC2541' else [72,88,104]):
                    idx = np.searchsorted(r,[mid-32,mid,mid+32])
                    for sym in (0,1):
                        star = (s+s[:,::-1])/2 if sym else s
                        bounds = interval(g[idx],star[idx])
                        rows.append(dict(name=name,mode=mode,key=case['key'],thick=case['thick'],
                                         eps=eps,mid=mid,sym=sym,passed=int(bounds is not None),
                                         lo=bounds[0] if bounds else '',hi=bounds[1] if bounds else '',
                                         **{f'd{k}':contrast((g+star*k/10)[idx]) for k in (5,6,7)}))
    for sym in (0,1):
        for eps in (8,16):
            group = [a for a in rows if a['name']==name and a['sym']==sym and a['eps']==eps]
            summary.append(dict(name=name,sym=sym,eps=eps,total=len(group),passed=sum(a['passed'] for a in group),
                                **{f'best{k}':min(a[f'd{k}'] for a in group) for k in (5,6,7)}))
assert len(rows)==320 and len(fields)==64
save('summary.csv',summary)
save('cases.csv',rows)
np.savez('forces.npz',r=r,**fields)
