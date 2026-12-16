"""Test even-force leakage in H I weighted odd bends with centred NFW controls."""
import numpy as np
from hgblur import target,star,W,disc,sky,sigma,mass,src,r,bend,rms,basis,save,fit
from hgq import rays

def bins(v):
    return (W@v).reshape(len(r),2,11)

def decompose(pair):
    p,m = pair
    odd = bend(bins(.5*(p-m)))
    even = bend(bins(.5*(p+m)))
    np.testing.assert_allclose(bend(bins(p)),odd+even,atol=1e-12)
    return odd,even

def nfw(x):
    return (np.log1p(x)-x/(1+x))/x**2

radius = np.linalg.norm(disc,axis=1)
direction = disc/radius[:,None]
def project(v,m):
    return v if m==0 else v-basis@(basis.T@v)

def train(a,t,q,halo,keep):
    # For each trial stellar shift, match the mean radial excess on training rings.
    mean = lambda z: bins(z)[keep].mean(axis=(1,2))
    h = mean(halo)
    def amplitude(z):
        return (h@mean(z))/(h@h)
    a0,c = amplitude(q-a),amplitude(t)
    y,x = bend(bins(q-a-a0*halo)),bend(bins(t-c*halo))
    shift = fit(y[[0,2]],x[[0,2]])
    amp = a0-shift*c
    assert amp>0
    np.testing.assert_allclose(amp,amplitude(q-a-shift*t),atol=1e-12)
    return shift,amp,rms(mean(q-a-shift*t-amp*halo))

old = np.load(src/'hgblur_1762438/bends.npz')
np.testing.assert_allclose(bend(bins(np.ones_like(radius))),0,atol=1e-13)
store = dict(disc=disc,mass=mass,sky=sky,sigma=sigma,r=r,rays=rays)
rows,summary,bank = [],[],{}
keep = np.isin(r,[40,72,104,136])
np.testing.assert_array_equal(r[~keep],[56,88,120])
for height in (4,8):
    for mesh,n,dx in [('base',288,4),('wide',576,4),('fine',576,2)]:
        key = f'{mesh}_{height}'
        print(key,flush=True)
        pixels = []
        aa,qq = target(n,dx,height,key,pixels)
        tt = star(n,dx,height,key,pixels)
        np.testing.assert_allclose([aa,qq,tt],old[key],atol=1e-11)
        vec = np.stack(pixels).reshape(3,2,len(disc),2)
        store[key] = vec
        a,q,t = -np.sum(vec*direction,axis=-1)*np.array([1.,-1.])[:,None]
        for pair,v in zip((a,q,t),(aa,qq,tt)):
            np.testing.assert_allclose(decompose(pair)[0],v[1],atol=1e-11)
        prev = fit((qq-aa)[1,[0,2]],tt[1,[0,2]])
        for rs in (44,88,176,352):
            halo = nfw(radius/rs)/nfw(88/rs)
            shift,amp,mean_err = train(a[0],t[0],q[0],halo,keep)
            for mode,d in [('frozen',prev),('refit',shift)]:
                if mode=='frozen':
                    h = bins(halo)[keep].mean(axis=(1,2))
                    amp0 = (h@bins(q[0]-a[0]-d*t[0])[keep].mean(axis=(1,2)))/(h@h)
                else:
                    amp0 = amp
                assert amp0>0
                residual = q-a-d*t-amp0*halo
                odd,even = decompose(residual)
                if mode=='frozen':
                    np.testing.assert_allclose(odd[1],old[key+'_88_1_0'],atol=1e-11)
                for m in (0,3):
                    u,v = project(odd[1],m),project(even[1],m)
                    z = u+v
                    bank[f'{key}_{rs}_{mode}_{m}'] = np.stack([u,v,z])
                    rows.append(dict(height=height,mesh=mesh,rs=rs,mode=mode,m=m,ml=.6+d,amp=amp0,
                                     mean_err=rms(bins(residual[0])[keep].mean(axis=(1,2))),
                                     odd=rms(u),leak=rms(v),full=rms(z),ratio=rms(v)/rms(u),
                                     changed=np.sum(u*z<0)))
for a in rows:
    if a['mesh']!='fine':
        continue
    h,rs,mode,m = [a[k] for k in ('height','rs','mode','m')]
    b,w,f = [bank[f'{mesh}_{h}_{rs}_{mode}_{m}'][2] for mesh in ('base','wide','fine')]
    summary.append(dict(**a,spacing=rms(f-b),box=rms(w-b)))
assert len(rows)==96 and len(summary)==32
save('cases.csv',rows)
save('summary.csv',summary)
np.savez('pixels.npz',**store)
np.savez('bends.npz',**bank)
