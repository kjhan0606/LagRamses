"""Test angular attenuation of the odd force contrast, without velocity data."""
import numpy as np
from scipy.ndimage import map_coordinates
from hgq import volume,sample,bend,rms,r,rays,points,src,save,read,X,Y,mass,h
from analyze_qumond_spherical_reference import (
    discrete_reference,A0_CGS,periodic_poisson,fourth_order_force)

geom, = [a for a in read(src/'hgphot_1762155/cases.csv') if
         a['name']=='NGC4414' and a['key']=='1_25p5' and float(a['thick'])==.2]
def rot(t):
    a = np.deg2rad(t)
    return np.array([[np.sin(a),np.cos(a)],[np.cos(a),-np.sin(a)]])
sky = np.diag([1,float(geom['q'])])@rot(float(geom['pa']))
xy = np.column_stack([X,Y])
disc = xy@np.linalg.inv(sky)
assert np.hypot(*disc.T).min()>0
sigma = 3600*np.array([h['BMAJ'],h['BMIN']])/np.sqrt(8*np.log(2))
beam = rot(h['BPA'])/sigma
W = []
for p in points@sky:
    d = (xy-p)@beam
    w = mass*np.exp(-.5*np.sum(d*d,axis=1))
    assert w.sum()>0
    W.append(w/w.sum())
W = np.array(W)
np.testing.assert_allclose(W.sum(1),1)
q0 = np.load(src/'hgq_1762368/forces.npz')
templates = np.load(src/'hgpml_1762402/components.npz')
np.testing.assert_array_equal(q0['rays'],rays)
np.testing.assert_array_equal(q0['r'],r)
theta = np.arange(-5,6)*np.pi/32
basis,_ = np.linalg.qr(np.column_stack([fn(m*theta) for m in (1,3) for fn in (np.cos,np.sin)]))

def observe(f,n,dx,previous,pixels=None):
    raw = sample([f],n,dx)[0]
    np.testing.assert_allclose(raw,previous,rtol=1e-10,atol=1e-10)
    layer = f[:2,:,:,n//2-1:n//2+1].mean(axis=3)
    odd = []
    for sign in (1,-1):
        uv = sign*disc.T/dx+n/2-.5
        assert uv.min()>=0 and uv.max()<n-1
        vec = np.stack([map_coordinates(a,uv,order=1) for a in layer],axis=1)
        if pixels is not None:
            pixels.append(vec)
        odd.append(-sign*(vec*disc).sum(axis=1)/np.linalg.norm(disc,axis=1))
    binned = (W@((odd[0]-odd[1])/2)).reshape(len(r),2,11)
    return np.stack([bend(raw),bend(binned)])

def target(n,dx,height,key,pixels=None):
    forces = discrete_reference(volume(n,dx,height,.6),dx,A0_CGS/1e-8)
    return np.stack([observe(f,n,dx,q0[key][j],pixels) for j,f in enumerate(forces)])

def star(n,dx,height,key,pixels=None):
    rho = volume(n,dx,height,1.,0.)
    force = fourth_order_force(periodic_poisson(rho,dx),dx)
    return observe(force,n,dx,templates[key][1],pixels)

def fit(y,x):
    return np.clip(np.sum(y*x)/np.sum(x*x),-.1,.1)

if __name__=='__main__':
    data,rows,summary = {},[],[]
    for height in (4,8):
        for mesh,n,dx in [('base',288,4),('wide',576,4),('fine',576,2)]:
            print(height,mesh,flush=True)
            key = f'{mesh}_{height}'
            a,q = target(n,dx,height,key)
            t = star(n,dx,height,key)
            data[key] = np.stack([a,q,t])
            for i,mid in enumerate((72,88,104)):
                keep = np.arange(3)!=i
                for j in (0,1):
                    shift = fit((q-a)[j,keep],t[j,keep])
                    v = (q-a)[j,i]-shift*t[j,i]
                    for m in (0,3):
                        z = v if m==0 else v-basis@(basis.T@v)
                        data[f'{key}_{mid}_{j}_{m}'] = z
                        rows.append(dict(height=height,mesh=mesh,mid=mid,beam=j,m=m,
                                         ml=.6+shift,rms=rms(z)))
    for height in (4,8):
        for mid in (72,88,104):
            for m in (0,3):
                b,w,f = [data[f'{mesh}_{height}_{mid}_1_{m}'] for mesh in ('base','wide','fine')]
                raw = data[f'fine_{height}_{mid}_0_{m}']
                other = data[f'fine_{12-height}_{mid}_1_{m}']
                summary.append(dict(height=height,mid=mid,m=m,raw=rms(raw),beam=rms(f),
                                    ratio=rms(f)/rms(raw),box=rms(w-b),spacing=rms(f-b),
                                    height_delta=rms(f-other),stable=np.sum((b*f>0)&(w*f>0)&(other*f>0))))
    save('summary.csv',summary)
    save('cases.csv',rows)
    np.savez('bends.npz',**data,sigma=sigma,sky=sky)
