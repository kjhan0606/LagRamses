"""Compare deposition and response kernels at the same 77 opposing pairs."""
from pathlib import Path
import numpy as np
from lvhis_na import read,save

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


base = Path('provenance/results')
old = {1.:np.load(base/'hgcore_1762281/forces.npz'),.5:np.load(base/'hgfine_1762282/forces.npz')}
thick = np.load(base/'hgz_1762299/forces.npz')
soft = np.load('forces.npz')
for bank in [*old.values(),soft,thick]:
    np.testing.assert_array_equal(bank['r'],np.arange(40,137,16))

cases = []
for row in read('cases.csv'):
    stem,eps,ref = row['tag'].rsplit('_',2)
    step = float(row['step'])
    a = old[step][f'NGC4414_{stem}_{eps}_{ref}']
    b = soft[f"{step}_{row['tag']}"]
    assert int(interval(*b) is not None)==int(row['passed'])
    for height in (4,8):
        c = thick[f'{step}_{stem}_{height}_{ref}']
        def result(g,s):
            return int(interval(g,s) is not None)
        def value(pair):
            return contrast(pair[0]+.6*pair[1])
        cases.append(dict(tag=stem,step=step,ref=ref,eps=eps,height=height,
                          original=result(*a),soft=result(*b),layer=result(*c),
                          gas=result(c[0],b[1]),star=result(b[0],c[1]),
                          original_d=value(a),soft_d=value(b),layer_d=value(c),
                          gas_d=value([c[0],b[1]]),star_d=value([b[0],c[1]])))
assert len(cases)==640
summary = []
for ref in ('isolated','32','16','8','point'):
    for eps in ('8','16'):
        for height in (4,8):
            group = [a for a in cases if (a['ref'],a['eps'],a['height'])==(ref,eps,height)]
            assert len(group)==32
            summary.append(dict(ref=ref,eps=eps,height=height,
                **{k:sum(a[k] for a in group) for k in ('original','soft','gas','star','layer')},
                flips=sum(a['original']!=a['soft'] for a in group),
                max_processing=max(abs(a['original_d']-a['soft_d']) for a in group),
                min_kernel=min(a['layer_d']-a['soft_d'] for a in group),
                max_kernel=max(a['layer_d']-a['soft_d'] for a in group)))
save('pairs.csv',cases)
save('swap.csv',summary)
