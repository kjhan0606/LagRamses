"""Angular W1 sensitivity at fixed radial luminosity and fixed gas maps."""
from n3621 import src,lv,rows,rays,r,mids,unit,stellar,G,xy,position,optimum
from lvhis_na import save
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from itertools import product
from pathlib import Path
import sys

image,h = fits.getdata(Path(sys.argv[1])/'1691m334_ac51.fits.gz',header=True)
assert h['BAND']==1 and h['COADDID']=='1691m334_ac51'
w = WCS(h).celestial
o = position(lv)
yy,xx = np.indices(image.shape)
sky = w.pixel_to_world(xx,yy).transform_to(o.skyoffset_frame())
e,n = sky.lon.arcsec,sky.lat.arcsec
bg = np.median([float(z['median']) for z in rows('lvhis_light_1761248/sky.csv')])
base = np.load(src/'n3621_relative_1761289/fields.npz')
np.testing.assert_array_equal(r,base['r'])
np.testing.assert_array_equal(rays,base['rays'])
trials,fields,meta = [],{},[]
radius = np.arange(4,984,8)

def weights(s,bins):
    x,y = xy(e-int(s['east']),n-int(s['north']))
    rad = np.hypot(x,y)
    ok = (rad<984)&np.isfinite(image)
    angle = np.arctan2(y[ok],x[ok])%(2*np.pi)
    code = (rad[ok]//8).astype(int)*bins+np.floor(angle*bins/(2*np.pi)).astype(int)
    parts = np.split(image[ok].astype(float)[np.argsort(code)],np.bincount(code,minlength=len(radius)*bins).cumsum()[:-1])
    med = np.array([np.median(p) if len(p) else 0 for p in parts]).reshape(-1,bins)
    count = np.array(list(map(len,parts))).reshape(-1,bins)
    bright = np.maximum(med-bg,0.)
    use = (count.min(1)>=5)&(bright.sum(1)>0)
    bright[~use] = 1.
    bright /= bright.mean(1,keepdims=True)
    meta.append(dict(origin=s['lo'],sectors=bins,first=radius[use].min(),active=use.sum()))
    return bright

def kernel(eps,S):
    theta = (np.arange(S)+.5)*2*np.pi/S
    x,y = radius[:,None]*np.cos(theta),radius[:,None]*np.sin(theta)
    # Integrate once per sector, then apply the same operator to every light model.
    col = []
    for axis in (x,y):
        col.append(-axis/(radius[:,None]**2+eps**2)**1.5)
    for rad in r.flat:
        for a,b in rays.reshape(-1,2):
            dx,dy = rad*a-x,rad*b-y
            col.append((dx*a+dy*b)/(dx*dx+dy*dy+eps**2)**1.5)
    return np.stack(col)*G/S

def mismatch(g):
    if np.min(g)<=0:
        return np.inf
    return np.max(abs(np.log10(g[:,0]/g[:,1])))

origins = [dict(lo=0,east=0,north=0)]+rows('lvhis_w1_1761130/symmetry.csv')
weights_by_key = {(int(s['lo']),b):weights(s,b) for s,b in product(origins,(16,32))}
for eps in (16,32):
    matrix = kernel(eps,1024)
    for bins in (16,32):
        A = matrix.reshape(len(matrix),len(radius),bins,-1).sum(-1).reshape(len(matrix),-1)
        for s in origins:
            k = int(s['lo'])
            variants,labels = [],[]
            for method,shift in product(['median','clipped'],[-1,0,1]):
                rr,m = stellar(k,method,shift,eps,True)
                np.testing.assert_array_equal(rr,radius)
                for model,core in [('axis',0),('even',0),('full',0),('full',64)]:
                    b = weights_by_key[k,bins].copy()
                    if model=='axis':
                        b[:] = 1
                    if model=='even':
                        b = (b+np.roll(b,bins//2,axis=1))/2
                    b[radius<core] = 1
                    mass = m[:,None]*b
                    np.testing.assert_allclose(mass.mean(1),m,atol=1e-14)
                    variants.append(mass.ravel())
                    labels.append((method,shift,model,core))
            for values,(method,shift,model,core) in zip((A@np.stack(variants).T).T,labels,strict=True):
                centre = values[:2]
                light = values[2:].reshape(5,3,2,11)
                if model in ('axis','even'):
                    assert np.linalg.norm(centre)<1e-20
                    np.testing.assert_allclose(light[:,:,0],light[:,:,1],atol=1e-20)
                if model=='axis':
                    np.testing.assert_allclose(light,np.broadcast_to(base[f's{k}_{eps}_{method}_{shift}'],light.shape),rtol=2e-5)
                tag = f'g4_{k}_{eps}'
                fields[f'{tag}_{bins}_{method}_{shift}_{model}_{core}'] = values
                for ml in (.5,.7):
                    g = base[tag]+ml*light
                    total = base['centre_'+tag]+ml*centre
                    for mid,z in zip(mids,g,strict=True):
                        trials.append(dict(origin=k,sectors=bins,eps=eps,method=method,shift=shift,
                            model=model,core=core,ml=ml,mid=mid,central=np.linalg.norm(total),
                            raw=mismatch(z),relative=mismatch(z-rays@total)))
assert len(trials)==3840
save('trials.csv',trials)
save('weights.csv',meta)
np.savez_compressed('fields.npz',**fields)
out = []
for model,core in [('axis',0),('even',0),('full',0),('full',64)]:
    for bins in (16,32):
        group = [t for t in trials if (t['model'],t['core'],t['sectors'])==(model,core,bins)]
        assert len(group)==480
        vals = np.array([t['relative'] for t in group])
        out.append(dict(model=model,core=core,sectors=bins,low=vals.min(),high=vals.max(),
                        noninward=(~np.isfinite(vals)).sum(),passes=(vals<=.05).sum(),
                        raw_pass=sum(t['raw']<=.05 for t in group)))
save('summary.csv',out)
