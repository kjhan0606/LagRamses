"""Test even-force leakage in H I weighted odd bends with centred NFW controls."""
import numpy as np
from hgblur import target,star,W,disc,sky,sigma,mass,src,r,bend,rms,basis,save,fit
from hgq import rays
import sys
from scipy.optimize import lsq_linear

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


keep = np.isin(r,[40,72,104,136])
pixels = np.load(sys.argv[2])
for name,value in dict(disc=disc,mass=mass,sigma=sigma,sky=sky,rays=rays,r=r).items():
    np.testing.assert_array_equal(pixels[name],value)
previous = np.load(src/'hgleak_1762479/bends.npz')
prior = read(src/'hgleak_1762479/cases.csv')
rows,summary = [],[]
def mean(z):
    return bins(z).mean(axis=(1,2))

def core(x):
    return (x-np.arctan(x))/x**2

for height in (4,8):
    for mesh in ('base','wide','fine'):
        key = f'{mesh}_{height}'
        vec = pixels[key]
        a,q,t = -np.sum(vec*direction,axis=-1)*np.array([1.,-1.])[:,None]
        for model,profile in [('nfw',nfw),('core',core)]:
            group = []
            for rs in (44,88,176,352):
                halo = profile(radius/rs)/profile(88/rs)
                mat = np.column_stack([mean(t[0]),mean(halo)])
                y = mean(q[0]-a[0])
                fitmean = lsq_linear(mat[keep],y[keep],bounds=([-.1,0],[.1,np.inf]),tol=1e-13)
                assert fitmean.success and fitmean.optimality<1e-8
                shift,amp = fitmean.x
                err = y-mat@fitmean.x
                residual = q-a-shift*t-amp*halo
                np.testing.assert_allclose(mean(residual[0]),err,atol=1e-11)
                odd,even = decompose(residual)
                u,v = odd[1],even[1]
                if model=='nfw':
                    old, = [o for o in prior if o['mesh']==mesh and int(o['height'])==height
                            and int(o['rs'])==rs and o['mode']=='refit' and o['m']=='0']
                    assert rms(err[keep])<=float(old['mean_err'])+1e-10
                    check = decompose(q-a-(float(old['ml'])-.6)*t-float(old['amp'])*halo)
                    np.testing.assert_allclose([z[1] for z in check],previous[f'{key}_{rs}_refit_0'][:2],atol=1e-11)
                group.append(dict(height=height,mesh=mesh,model=model,rs=rs,ml=shift+.6,amp=amp,
                                  train=rms(err[keep]),held=rms(err[~keep]),odd=rms(u),leak=rms(v),
                                  full=rms(u+v),ratio=rms(v)/rms(u),changed=np.sum(u*(u+v)<0),
                                  projected=rms(project(u+v,3))))
            rows.extend(group)
            summary.append(min(group,key=lambda row:row['train']))
save('cases.csv',rows)
save('summary.csv',summary)
