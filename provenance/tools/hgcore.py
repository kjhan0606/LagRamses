"""Mass-based frame tests for the frozen HALOGAS radii."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import label
from astropy.io import fits
from astropy.constants import G,M_sun,pc
from lvhis_na import read,save,position,WCS

root = Path(sys.argv[1])
factor = 2 if sys.argv[2:]==['fine'] else 1
half = 32*factor
src = Path('provenance/results')
unit = np.column_stack([f(np.arange(-5,6)*np.pi/32) for f in (np.cos,np.sin)])
r = np.arange(40,137,16)
rays = np.stack([unit,-unit])
points = (r[:,None,None,None]*rays).reshape(-1,2)
scale = G.value*M_sun.value/pc.value**2/1e-10
light = 1e6/3631*10**(.4*6.02)/100

def field(x,y,m,eps):
    # Nearest-grid mass deposition, then direct isolated forces at exact rays.
    ij = np.rint(np.column_stack([x,y])*factor).astype(int)
    lo = ij.min(0)
    shape = ij.max(0)-lo+1
    weight = np.bincount(np.ravel_multi_index((ij-lo).T,shape),weights=m)
    use = np.flatnonzero(weight)
    xy = (np.array(np.unravel_index(use,shape)).T+lo)/factor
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
def aperture(x,y,m,eps,tracer):
    from scipy.signal import fftconvolve
    ij = np.rint(np.column_stack([x,y])*factor).astype(int)
    lo,hi = ij.min(0),ij.max(0)
    shape = hi-lo+1
    source = np.zeros(shape)
    np.add.at(source,tuple((ij-lo).T),m)
    # Keep the central 32 arcsec on each side.
    X,Y = np.ogrid[-half-hi[0]:half+1-lo[0],-half-hi[1]:half+1-lo[1]]
    X,Y = X/factor,Y/factor
    common = -scale/(X*X+Y*Y+eps**2)**1.5
    arr = np.stack([fftconvolve(source,common*d,mode='valid') for d in (X,Y)],axis=-1)
    assert arr.shape==(2*half+1,2*half+1,2)
    for p in ([0,0],[13,-7],[-32,32]):
        d = (ij-p)/factor
        direct = (m/(np.sum(d*d,axis=1)+eps**2)**1.5)@d*scale
        np.testing.assert_allclose(arr[p[0]+half,p[1]+half],direct,atol=1e-11,rtol=1e-10)
    ans = {'point':arr[half,half],'isolated':np.zeros(2)}
    tx,ty,wt = tracer
    for radius in (8,16,32):
        inside = tx**2+ty**2<=(radius*factor)**2
        ans[str(radius)] = np.average(arr[tx[inside]+half,ty[inside]+half],axis=0,weights=wt[inside])
    return ans

testx = np.array([-3,1,4])
testy = np.array([2,0,-4])
testm = np.array([2.,3.,1.])
example = (testx,testy,testm)
np.testing.assert_allclose(aperture(*example,8,(testx*factor,testy*factor,testm))['8'],0,atol=1e-13)
previous = np.load(src/'hgmatch_1762246/forces.npz')
np.testing.assert_array_equal(previous['r'],r)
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
                tracer = (*np.rint(np.array([a[cut],b[cut]])*factor).astype(int),flux)
                gas_ref = aperture(*rotate(X,Y),mass,eps,tracer)
                star_ref = aperture(a[cut],b[cut],flux,eps,tracer)
                count = 7 if name=='NGC4414' else 6
                if factor==1:
                    np.testing.assert_allclose(previous[tag],np.stack([g,s]),atol=1e-11,rtol=1e-10)
                for label_ref in gas_ref:
                    def corrected(data,ref):
                        return data[:count]+rays@(ref[label_ref]-ref['point'])
                    gc = corrected(g,gas_ref)
                    sc = corrected(s,star_ref)
                    bounds = interval(gc,sc)
                    delta = gas_ref[label_ref]+.6*star_ref[label_ref]
                    rows.append(dict(tag=tag,name=name,eps=eps,ref=label_ref,passed=int(bounds is not None),
                                     lo=bounds[0] if bounds else '',hi=bounds[1] if bounds else '',
                                     ax=delta[0],ay=delta[1],
                                     **{f'd{k}':contrast(gc+sc*k/10) for k in (5,6,7)}))
                    fields[tag+'_'+label_ref] = np.stack([gc,sc])
    for ref in ('point','8','16','32','isolated'):
        for eps in (8,16):
            group = [a for a in rows if (a['name'],a['ref'],a['eps'])==(name,ref,eps)]
            assert len(group)==16
            common = all(a['passed'] for a in group)
            lo = max(a['lo'] for a in group) if common else 1.
            hi = min(a['hi'] for a in group) if common else 0.
            summary.append(dict(name=name,ref=ref,eps=eps,passed=sum(a['passed'] for a in group),
                                lo=lo if lo<=hi else '',hi=hi if lo<=hi else '',
                                best6=min(a['d6'] for a in group),worst6=max(a['d6'] for a in group)))
assert len(rows)==320 and len(fields)==320
save('summary.csv',summary)
save('cases.csv',rows)
np.savez('forces.npz',r=r,**fields)
if factor==2:
    baseline = src/'hgcore_1762281'
    old = read(baseline/'cases.csv')
    assert len(old)==len(rows)
    changes = []
    with np.load(baseline/'forces.npz') as coarse:
        for oldrow,new in zip(old,rows):
            tag,ref = new['tag'],new['ref']
            assert (tag,ref)==(oldrow['tag'],oldrow['ref'])
            key = tag+'_'+ref
            a,b = coarse[key],fields[key]
            delta = max(abs(a[0]-b[0]+k*(a[1]-b[1])).max() for k in (.5,.7))
            changes.append(dict(name=new['name'],eps=new['eps'],ref=ref,
                                flip=int(int(oldrow['passed'])!=new['passed']),
                                max_abs=delta,d6=abs(new['d6']-float(oldrow['d6']))))
    out = []
    for row in summary:
        group = [a for a in changes if all(a[k]==row[k] for k in ('name','eps','ref'))]
        assert len(group)==16
        out.append(dict(name=row['name'],eps=row['eps'],ref=row['ref'],
                        flips=sum(a['flip'] for a in group),max_abs=max(a['max_abs'] for a in group),
                        max_d6=max(a['d6'] for a in group)))
    save('changes.csv',out)
