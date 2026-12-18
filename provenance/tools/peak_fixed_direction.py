"""Separate amplitude and angular contributions to the squared vector residual."""
from pathlib import Path
import json
import numpy as np

def split(f,g):
    F,G=np.linalg.norm(f,axis=1),np.linalg.norm(g,axis=1)
    assert np.all(F>0) and np.all(G>0)
    unit_f,unit_g=f/F[:,None],g/G[:,None]
    a=np.vdot(f,g)/(G@G)
    assert a>0
    power=F@F
    err=np.sum((f-a*g)**2,axis=1)
    amplitude=(F-a*G)**2
    angle=a*F*G*np.sum((unit_f-unit_g)**2,axis=1)
    np.testing.assert_allclose((amplitude+angle)/power,err/power,rtol=1e-11,atol=1e-17)
    theta=np.degrees(np.arctan2(np.linalg.norm(np.cross(unit_f,unit_g),axis=1),
                                np.sum(unit_f*unit_g,axis=1)))
    local=np.maximum(0,np.sum(f*unit_g,axis=1))
    remainder=f-local[:,None]*unit_g
    np.testing.assert_allclose(np.sum(remainder**2)+np.sum((local-a*G)**2),err.sum(),rtol=1e-12,atol=0)
    return dict(alpha=a,residual=np.sqrt(err.sum()/power),angular_share=angle.sum()/err.sum(),
                amplitude_share=amplitude.sum()/err.sum(),local_nonnegative_residual=np.linalg.norm(remainder)/np.sqrt(power),
                magnitude_only_residual=np.linalg.norm(F-(F@G)/(G@G)*G)/np.sqrt(power),
                angle_degrees_p10_p50_p90=np.percentile(theta,[10,50,90]).tolist(),
                obtuse=int(np.sum(theta>90)),mean_vector_power_fraction=len(f)*np.sum(f.mean(0)**2)/power)

g0=np.eye(3)
parallel=split(np.diag([1.,2.,3.]),g0)
assert parallel['angular_share']==parallel['local_nonnegative_residual']==0
rot=split(np.array([[.6,.8,0],[-.8,.6,0],[0,0,1.]]),g0)
np.testing.assert_allclose(rot['local_nonnegative_residual'],.8*np.sqrt(2/3))
assert rot['magnitude_only_residual']==0
ref=json.loads(Path('ratio/summary.json').read_text())
early=Path('early').is_dir()
x,y=[np.load(Path('early' if early else m,'vectors.npz'),allow_pickle=False) for m in 'qn']
np.testing.assert_array_equal(x['centres'],y['centres'])
out={}
for r in ('365','729','1000'):
    row=out[r]={}
    for k in ('13','14'):
        f,g=x['q'+k+'_'+r],y['n'+k+'_'+r]
        assert f.shape==g.shape==(343,3)
        full=split(f,g)
        base=ref['inner_pc'][r][k]
        np.testing.assert_allclose([full['alpha'],full['residual']],[base['scalar_fit'],base['relative_residual']],rtol=1e-12)
        row[k]=dict(full=full,centred=split(f-f.mean(0),g-g.mean(0)))
print(json.dumps(dict(epoch=ref['epoch'],inner_pc=out),indent=2,allow_nan=False))
