"""Measure the dependence of compensated acceleration on the CIC grid origin."""
import json
import numpy as np
from peak_particle_phase import read,centres,deposit,bits
from peak_force_kernel import kernel

ref=np.genfromtxt('forces.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
def saved(level,r,method):
    t=ref[(ref['level']==level)&(ref['radius']==r)&(ref['method']==method)]
    np.testing.assert_array_equal(np.stack([t[k] for k in 'ijk'],1),centres)
    return np.stack([t[k] for k in ('gx','gy','gz')],1)

norm=np.linalg.norm
values={}
for level,h in [(13,2),(14,1)]:
    x,m,scale=read('l'+str(level),level)
    assert abs(centres).max()+16+h<=68
    n=16//h
    j=np.indices((2*n,)*3).reshape(3,-1).T-n
    for offset in bits*.5:
        g=deposit(x,m,h,offset)
        dx=(j+offset)*h
        d=norm(dx,axis=1)
        # At d=16 the two enclosed fractions are identical.
        for r in (4,8):
            k=(kernel(d,r)-kernel(d,16))[:,None]*dx/(4*np.pi)
            np.testing.assert_allclose(k.sum(0),0,atol=1e-14)
            a=scale*np.array([g[tuple((j+p//h+len(g)//2).T)]@k for p in centres])
            assert np.isfinite(a).all()
            values.setdefault((level,r),[]).append(a)
            if np.all(offset==.5):
                np.testing.assert_allclose(a,saved(level,r,'cic'),atol=1e-24,rtol=1e-10)
        del g
    del x,m

out={}
for r in (4,8):
    row=out[r]={}
    for level in (13,14):
        v=np.array(values[level,r])
        direct=saved(level,r,'direct')
        avg=v.mean(0)
        phase=np.mean(np.sum((v-avg)**2,axis=(1,2)))
        np.testing.assert_allclose(np.mean(np.sum((v-direct)**2,axis=(1,2))),
                                   phase+norm(avg-direct)**2,rtol=1e-12,atol=0)
        row[level]=dict(native_error=norm(v[-1]-direct)/norm(direct),
                        mean_error=norm(avg-direct)/norm(direct),phase_rms=np.sqrt(phase)/norm(direct))
    t=saved(13,r,'amr')-saved(14,r,'amr')
    direct_delta=saved(13,r,'direct')-saved(14,r,'direct')
    native=values[13,r][-1]-values[14,r][-1]
    mean=np.mean(values[13,r],0)-np.mean(values[14,r],0)
    terms=dict(direct=direct_delta,mean_minus_direct=mean-direct_delta,native_minus_mean=native-mean,
               residual=t-native)
    row['projection']={k:np.vdot(a,t)/np.vdot(t,t) for k,a in terms.items()}
    np.testing.assert_allclose(sum(row['projection'].values()),1,atol=1e-13,rtol=0)
    row['averaged_gap']=norm(mean)/norm(np.mean(values[14,r],0))
np.savez_compressed('phase.npz',offsets=bits*.5,centres=centres,
                    **{f'l{l}_r{r}':a for (l,r),a in values.items()})
print(json.dumps(out,indent=2,allow_nan=False))
