"""Compare local gas structure across two concentric, normalized windows."""
from pathlib import Path
import json
import numpy as np

def samples(path):
    t=np.loadtxt(path)
    assert np.isfinite(t).all() and len(t)==686
    by_radius=[]
    for r in (8,16):
        a=t[t[:,3]==r]
        assert len(np.unique(a[:,:3],axis=0))==len(a)==343
        by_radius.append(a[np.lexsort(a[:,:3].T)])
    a,b=by_radius
    np.testing.assert_array_equal(a[:,:3],b[:,:3])
    return np.stack(by_radius)

def rms(x):
    return float(np.sqrt(np.mean(x*x)))

def compare(a,b):
    assert rms(a)>0 and rms(b)>0
    return dict(first_rms=rms(a),second_rms=rms(b),ratio=rms(a)/rms(b),
                relative_distance=rms(a-b)/rms(b),cosine=float(np.mean(a*b)/(rms(a)*rms(b))))

t=samples('contrast.tsv')
values=dict(l0=t[:,:,4],l=t[:,:,5],q0=t[:,:,6],q=t[:,:,7])
pairs=['q0 l0','q l','q q0','l l0']
if Path('newton.tsv').exists():
    n=samples('newton.tsv')
    p=samples('paired.tsv')
    for s in n,p:
        np.testing.assert_array_equal(t[:,:,:4],s[:,:,:4])
    # Both baryon-only runs use the same a, box, Omega_b and H0.
    factor=p[:,:,7]/values['q']
    assert (factor>0).all()
    np.testing.assert_allclose(factor/factor[:,:1],1,rtol=1e-12)
    values['n']=n[:,:,4]/factor
    pairs+=['n q0','q n']
out={}
for name,func in [('inner',lambda x:x[0]),('outer',lambda x:x[1]),
                  ('inner_minus_outer',lambda x:x[0]-x[1])]:
    fields={k:func(x) for k,x in values.items()}
    out[name]={key:compare(*(fields[k] for k in key.split())) for key in pairs}
    if 'n' in fields:
        out[name]['q_minus_n_vs_n_minus_initial']=compare(fields['q']-fields['n'],fields['n']-fields['q0'])
print(json.dumps(out,indent=2,allow_nan=False))
