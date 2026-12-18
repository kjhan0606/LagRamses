"""Compare matched vector fields and their response to a change of gravity."""
import json
from pathlib import Path
import numpy as np

def report(b):
    return json.loads(Path(b,'summary.json').read_text())
def vectors(b):
    return np.load(Path(b,'vectors.npz'),allow_pickle=False)
norm=np.linalg.norm
early=Path('early').is_dir()
q,n=('early','early') if early else ('q','n')
x,y=vectors(q),vectors(n)
a,b=report(q),report(n)
np.testing.assert_array_equal(x['centres'],y['centres'])
assert x['centres'].shape==(343,3)
assert a['outer_pc']==b['outer_pc']==1458
np.testing.assert_allclose(a['epoch'],b['epoch'],rtol=1e-11,atol=0)
if not early:
    steps=[report(d)['aexp'] for d in ('q13','n13','n14')]
    for t in steps:
        assert len(t)==161
        np.testing.assert_allclose(t,steps[0],rtol=0,atol=1e-11)
        np.testing.assert_allclose(t[159],a['epoch'],rtol=1e-11,atol=0)
    np.testing.assert_allclose(steps[0][8:],report('q14')['epochs'],rtol=0,atol=1e-11)
out={}
for r in ('365','729','1000'):
    row=out[r]={}
    diff=[]
    for k in ('13','14'):
        f,g=x['q'+k+'_'+r],y['n'+k+'_'+r]
        assert f.shape==g.shape==(343,3)
        for v,src,m in [(f,a,'q'),(g,b,'n')]:
            np.testing.assert_allclose(norm(v)/np.sqrt(len(v)),src['inner_pc'][r][m]['rms'+k],rtol=1e-12,atol=0)
        ratio=norm(f)/norm(g)
        cosine=np.vdot(f,g)/norm(f)/norm(g)
        alpha=np.vdot(f,g)/np.vdot(g,g)
        residual=norm(f-alpha*g)/norm(f)
        np.testing.assert_allclose(residual**2+cosine**2,1,rtol=1e-12)
        if early:
            ref=a['inner_pc'][r]['qn'+k]
            np.testing.assert_allclose([ratio,cosine],[ref['ratio'],ref['cosine']],rtol=1e-12)
        row[k]=dict(ratio=ratio,cosine=cosine,scalar_fit=alpha,relative_residual=residual)
        diff.append(f-g)
    row['response_resolution_difference']=norm(diff[0]-diff[1])/norm(diff[1])
    row['ratio_change']=row['13']['ratio']/row['14']['ratio']-1
print(json.dumps(dict(epoch=a['epoch'],inner_pc=out),indent=2,allow_nan=False))
