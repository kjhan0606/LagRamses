"""Fit a spherical-halo comparator using only same-mesh Newtonian fields."""
import numpy as np
from hgq import volume,sample,bend,rms,r,rays,src,read,save
from analyze_qumond_spherical_reference import periodic_poisson,fourth_order_force

def component(n,dx,h,ml,gas):
    rho = volume(n,dx,h,ml,gas)
    phi = periodic_poisson(rho,dx)
    del rho
    force = fourth_order_force(phi,dx)
    return sample([force],n,dx)[0]

def fit(y,x):
    norm = (x*x).sum()
    assert norm>0
    return np.clip((x*y).sum()/norm,.5,.7)

test = np.arange(33).reshape(3,11)
np.testing.assert_allclose(fit(.64*test,test),.64)
assert fit(.75*test,test)==.7
old = read(src/'hgqfit_1762389/cases.csv')
q0 = np.load(src/'hgq_1762368/forces.npz')
np.testing.assert_array_equal(q0['r'],r)
np.testing.assert_array_equal(q0['rays'],rays)
fields,errors = {},{}
cases,summary,held = [],[],[]
for mesh,n,dx in [('base',288,4),('wide',576,4),('fine',576,2)]:
    for h in (4,8):
        print(mesh,h,flush=True)
        gas = component(n,dx,h,0.,1.)
        star = component(n,dx,h,1.,0.)
        fields[f'{mesh}_{h}'] = np.stack([gas,star])
        a,q = q0[f'{mesh}_{h}']
        np.testing.assert_allclose(gas+.6*star,a,atol=1e-10,rtol=1e-10)
    for h in (4,8):
        a,q = q0[f'{mesh}_{h}']
        for comp in (4,8):
            gas,star = fields[f'{mesh}_{comp}']
            y,x = bend(q-gas),bend(star)
            ml = fit(y,x)
            residual = y-ml*x
            np.testing.assert_allclose(residual,bend(q-gas-ml*star),atol=1e-12)
            before = rms(bend(q-a))
            prev, = [v for v in old if (v['h'],v['comp'],v['mesh'])==(str(h),str(comp),mesh)]
            np.testing.assert_allclose(float(prev['before']),before)
            pooled = []
            for i,mid in enumerate((72,88,104)):
                keep = np.arange(3)!=i
                coef = fit(y[keep],x[keep])
                z = y[i]-coef*x[i]
                pooled.append(z)
                held.append(dict(mesh=mesh,h=h,comp=comp,mid=mid,ml=coef,
                                 fixed=rms(bend(q-a)[i]),training=rms(y[keep]-coef*x[keep]),
                                 omitted=rms(z),joint=rms(residual[i])))
            errors[mesh,h,comp] = residual
            cases.append(dict(mesh=mesh,h=h,comp=comp,ml=ml,before=before,after=rms(residual),
                              ratio=rms(residual)/before,omitted=rms(np.array(pooled)),
                              shift_ml=ml-float(prev['ml']),shift_rms=rms(residual)-float(prev['after']),
                              closure=np.max(abs(a-fields[f'{mesh}_{h}'][0]-.6*fields[f'{mesh}_{h}'][1]))))
for row in cases:
    if row['mesh']=='fine':
        b,w,f = [errors[k,row['h'],row['comp']] for k in ('base','wide','fine')]
        summary.append(dict(**row,box=rms(w-b),resolution=rms(f-b)))
assert len(summary)==4 and len(cases)==12 and len(held)==36
save('summary.csv',summary)
save('cases.csv',cases)
save('held.csv',held)
np.savez('components.npz',r=r,rays=rays,**fields)
