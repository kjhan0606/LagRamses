"""Validate 13 synchronized force samples against the 12-step census-only control."""
import json
from pathlib import Path
import sys
import numpy as np
from g480_torque import lattice, moment, angle, bound
from g480_scale import vector, shear, tensors, write

ROOT = Path('provenance/results')


def analyze(prior,level=11,threshold=8):
    assert level in (11,12)
    assert threshold==8 or (threshold==4 and level==11)
    data = json.loads(Path('evolution.json').read_text())
    if level==11:
        ref = json.loads((ROOT/'g480_evolve_1758757/evolution.json').read_text())
        keys = ('history','particle_signature','grid_counts','energy') if threshold==8 else (
            'initial_counts','particle_signature','traced_sites')
        for key in keys:
            assert ref[key]==data[key],key
    epochs = [np.fromfile(prior,dtype='<f8',count=1)[0]]+[data['history'][str(i)]['a'] for i in range(1,13)]
    assert np.all(np.diff(epochs)>0)
    lines = [line.split() for line in Path('run.log').read_text().splitlines() if 'G480_SERIES_FORCE' in line]
    assert len(lines)==len(epochs)==len(list(Path('.').glob('forces_*.bin')))
    with np.load(ROOT/'g480_members_1758840/labels.npz') as labels:
        x = lattice(labels['xyz'])
        votes = labels['virial_votes']
        regions = dict(virial_all=votes==5,virial_any=votes>0,inner_any=labels['inner_votes']>0,full=votes>=0)
    rows = []
    for i,(line,a) in enumerate(zip(lines,epochs,strict=True)):
        tag,n,scale,count = line
        assert tag=='G480_SERIES_FORCE' and int(n)==i+1 and int(count)==2930*8**(level-8)
        raw = np.fromfile(f'forces_{i+1:04d}.bin',dtype='<f8')
        np.testing.assert_allclose([float(scale),raw[0]],a,atol=1e-15,rtol=0)
        if i==0:
            np.testing.assert_allclose(raw,np.fromfile(prior,dtype='<f8'),rtol=1e-12,atol=1e-18)
        z = raw[1:].reshape(2930,64,10)/8**(level-10)
        assert np.isfinite(z).all() and np.all(z[:,:,0]==1)
        assert np.all((z[:,:,1:3]>=0)&(z[:,:,1:3]<=1))
        g = z[:,:,3:6]
        var = z[:,:,6]-np.sum(g*g,axis=-1)
        assert var.min()>=-1e-12*z[:,:,6].max()
        if i==0:
            g0 = g.copy()
        for region,take in regions.items():
            u,v = g0[take],g[take]
            first,t = moment(x[take],u),moment(x[take],v)
            vec = vector(u,v)
            tidal = tensors(shear(u),shear(v))
            rows.append(dict(step=i,a=a,region=region,parents=take.sum(),fallback=z[take,:,1].mean(),
                             coarser=z[take,:,2].mean(),gain=vec['gain'],residual=vec['fitted_fractional_rms'],
                             shear_gain=tidal['gain'],shear_residual=tidal['fitted_fractional_rms'],
                             torque_rotation_deg=angle(first,t),torque_ratio=np.linalg.norm(t)/np.linalg.norm(first),
                             torque_bound_fraction=bound(var[take].mean(),level)/np.linalg.norm(t)))
    write(Path('epochs.csv'),rows)


if __name__=='__main__':
    analyze(Path(sys.argv[1]))
