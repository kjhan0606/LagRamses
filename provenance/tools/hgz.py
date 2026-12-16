"""Isolated Newtonian fields of finite exponential layers in NGC 4414."""
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import label
from astropy.io import fits
from astropy.constants import G,M_sun,pc
from lvhis_na import read,save,position,WCS

root = Path(sys.argv[1])
assert sys.argv[2:] in ([],['plummer'])
plummer = sys.argv[2:]==['plummer']
widths = (8,16) if plummer else (4,8)
src = Path('provenance/results')
unit = np.column_stack([f(np.arange(-5,6)*np.pi/32) for f in (np.cos,np.sin)])
r = np.arange(40,137,16)
rays = np.stack([unit,-unit])
points = (r[:,None,None,None]*rays).reshape(-1,2)
scale = G.value*M_sun.value/pc.value**2/1e-10
light = 1e6/3631*10**(.4*6.02)/100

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
from functools import lru_cache
from scipy.integrate import quad_vec,quad
from scipy.fft import rfft2,irfft2,next_fast_len
from scipy.ndimage import map_coordinates

def probability(z,h,t):
    # Absolute height difference between two independent bilateral exponentials.
    if t==0:
        return np.exp(-z/h)/h
    if t==h:
        return (1+z/h)*np.exp(-z/h)/(2*h)
    return (h*np.exp(-z/h)-t*np.exp(-z/t))/(h*h-t*t)

@lru_cache(None)
def table(h,t):
    np.testing.assert_allclose(quad(lambda z: probability(z,h,t),0,np.inf)[0],1,atol=1e-10)
    radius = np.geomspace(.25,4096,8193)
    # Dimensionless reduction relative to a point in the midplane.
    val,err = quad_vec(lambda z: probability(z,h,t)/(1+(z/radius)**2)**1.5,
                       0,np.inf,epsabs=1e-11,epsrel=1e-11)
    assert err<1e-8 and np.all((val>0)&(val<=1))
    for d in (.5,1,5.5,19,320):
        exact = quad(lambda z: probability(z,h,t)/(1+(z/d)**2)**1.5,0,np.inf)[0]
        np.testing.assert_allclose(np.interp(d,radius,val),exact,rtol=1e-6)
    return radius,val

def deposit(x,y,m,step):
    # CIC weights on an open, origin-centred mesh.
    p = np.array([x,y])/step
    ij = np.floor(p).astype(int)
    dx,dy = p-ij
    size = max(int(np.abs(ij).max())+2,round(140/step))
    out = np.zeros((2*size+1,)*2)
    for i,wx in enumerate((1-dx,dx)):
        for j,wy in enumerate((1-dy,dy)):
            np.add.at(out,(size+ij[0]+i,size+ij[1]+j),m*wx*wy)
    np.testing.assert_allclose(out.sum(),m.sum(),rtol=1e-12)
    return out

def field3(surface,step,h,t,half):
    # No wrapped images can reach the requested central square.
    k = len(surface)//2
    n = next_fast_len(2*(k+half)+1)
    x = np.rint(np.fft.fftfreq(n)*n)*step
    d = np.hypot(x[:,None],x)
    assert d.max()<4096
    d[0,0] = 1
    if plummer:
        kernel = -scale/(d*d+h*h)**1.5
    else:
        kernel = -scale*np.interp(d,*table(h,t))/d**3
    kernel[0,0] = 0
    spec = rfft2(surface,s=(n,n))
    sl = slice(k-half,k+half+1)
    acc = np.stack([irfft2(spec*rfft2(kernel*axis),s=(n,n))[sl,sl].copy()
                    for axis in (x[:,None],x)],axis=-1)
    i,j = np.nonzero(surface)
    for a,b in [(0,0),(half,-half)]:
        u,v = k+a-i,k+b-j
        direct = (surface[i,j]*kernel[u,v])@np.column_stack([u,v])*step
        np.testing.assert_allclose(acc[half+a,half+b],direct,atol=1e-10,rtol=1e-10)
    return acc

def measure(surface,tracer,step,h,t):
    m = round(138/step)
    core = round(32/step)
    mid = field3(surface,step,h,0,m)
    force = np.stack([map_coordinates(v,(points/step+m).T,order=1)
                      for v in mid.transpose(2,0,1)],axis=-1).reshape(len(r),2,11,2)
    if plummer:
        weighted = mid[m-core:m+core+1,m-core:m+core+1]
    else:
        weighted = field3(surface,step,h,t,core)
    k = len(tracer)//2
    w = tracer[k-core:k+core+1,k-core:k+core+1]
    q = np.arange(-core,core+1)*step
    distance = np.hypot(q[:,None],q)
    refs = {'point':mid[m,m],'isolated':np.zeros(2)}
    for rad in (8,16,32):
        inside = distance<=rad
        refs[str(rad)] = np.average(weighted[inside],axis=0,weights=w[inside])
    return {key:-np.sum((force-ref)*rays,axis=-1) for key,ref in refs.items()}

# Test the equal-height and unequal-height kernels with a symmetric mass.
test = deposit(np.array([-8.,8.]),np.zeros(2),np.ones(2),1)
for a in measure(test,test,1,4,4).values():
    np.testing.assert_allclose(a[:,0],a[:,1],atol=1e-13)

def spread(e,n,weight,mat,count):
    # Approximate each footprint by its local linear WCS parallelogram.
    u = (np.arange(count)+.5)/count-.5
    shifts = np.array(np.meshgrid(u,u)).reshape(2,-1).T@mat.T*3600
    return ((e[:,None]+shifts[:,0]).ravel(),(n[:,None]+shifts[:,1]).ravel(),
            np.repeat(weight/count**2,count**2))

rows,summary,fields = [],[],{}
for phot in read(src/'hgphot_inputs/phot.csv'):
    name = phot['object']
    if name!="NGC4414":
        continue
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
    gas_input = spread(X,Y,mass,WCS(h).celestial.pixel_scale_matrix,8)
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
            star_input = spread(E[cut],N[cut],flux,WCS(H).celestial.pixel_scale_matrix,2)
            for step in (1.,.5):
                def surface(data):
                    x,y,m = data
                    return deposit(*rotate(x,y),m,step)
                stars = surface(star_input)
                gasmap = surface(gas_input)
                for height in widths:
                    gs = measure(stars,stars,step,height,height)
                    gg = measure(gasmap,stars,step,height if plummer else height/2,height)
                    for ref in gs:
                        tag = f"{mode}_{case['key']}_{case['thick']}_{height}_{ref}"
                        g,s = gg[ref],gs[ref]
                        bounds = interval(g,s)
                        fields[f'{step}_{tag}'] = np.stack([g,s])
                        rows.append(dict(tag=tag,step=step,height=height,ref=ref,
                                         passed=int(bounds is not None),
                                         lo=bounds[0] if bounds else '',hi=bounds[1] if bounds else '',
                                         d6=contrast(g+.6*s)))
assert len(fields)==320 and len(rows)==320
for height in widths:
    for ref in ('point','8','16','32','isolated'):
        group = [a for a in rows if a['height']==height and a['ref']==ref]
        coarse,fine = [{a['tag']:a for a in group if a['step']==v} for v in (1.,.5)]
        assert coarse.keys()==fine.keys() and len(fine)==16
        summary.append(dict(height=height,ref=ref,coarse=sum(a['passed'] for a in coarse.values()),
                            fine=sum(a['passed'] for a in fine.values()),
                            flips=sum(fine[k]['passed']!=coarse[k]['passed'] for k in fine),
                            delta=max(abs(fine[k]['d6']-coarse[k]['d6']) for k in fine),
                            best=min(a['d6'] for a in fine.values()),worst=max(a['d6'] for a in fine.values())))
save('cases.csv',rows)
save('summary.csv',summary)
np.savez('forces.npz',r=r,**fields)
