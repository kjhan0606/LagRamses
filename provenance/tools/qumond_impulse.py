"""Both kicks on the recorded orbit. No feedback of the alternative trajectories."""
import json
from pathlib import Path
import numpy as np
from qumond_fresh_edges import reference
from qumond_pad import trial

prior=json.loads(Path('pad.json').read_text())
edges=json.loads(Path('edges.json').read_text())
birth=np.loadtxt('sinks_epoch_00006.tsv')[4:7]
forces=[]
sizes=[]
timesteps=[]
recorded=[]
norm=np.linalg.norm
for i in range(3,8):
    step=np.loadtxt(f'sink_step_{i:05d}.tsv')
    timesteps.append(step[4])
    recorded.append(step[23:26]-step[8:11])
    for j in (2*i,2*i+1):
        with open(f'composite_epoch_{j:05d}_leaf.tsv') as stream:
            coeff,a0,*ext=map(float,next(stream).split()[2:])
            assert not any(ext)
            scale=float(next(stream).split()[2])
            clock=next(stream)
            rows=np.loadtxt(stream)
        with open(f'sinks_epoch_{j:05d}.tsv') as stream:
            width=float(next(stream).split()[2])
            assert clock==next(stream)
            body=np.loadtxt(stream)
        np.testing.assert_array_equal(body[:4],step[:4])
        np.testing.assert_array_equal(body[4:7],step[17:20] if j%2 else step[5:8])
        np.testing.assert_array_equal(body[10:13],step[20:23] if j%2 else step[11:14])
        refs=[reference(rows,n,coeff,a0,body[4:7],width)[1] for n in (128,256)]
        direct=refs[1]
        ref={str(j):dict(direct=direct)}
        fixed,=trial(j,ref,layouts=((6,4),),anchor=birth)
        moving,=trial(j,ref,layouts=((6,4),))
        if str(j) in prior:
            np.testing.assert_allclose(direct,edges[str(j)]['direct'],rtol=1e-12,atol=1e-16)
            np.testing.assert_allclose(moving['acceleration'],prior[str(j)][6]['acceleration'],
                                       rtol=1e-12,atol=1e-16)
        sizes.append([fixed['leaves'],moving['leaves']])
        forces.append([*refs,body[10:13],fixed['acceleration'],moving['acceleration']])

dt=np.array(timesteps)
forces=np.array(forces)
assert np.isfinite(forces).all() and min(dt)>0 and len(set(s[0] for s in sizes))==1
impulses=(forces[::2]+forces[1::2])*.5*dt[:,None,None]
np.testing.assert_allclose(impulses[:,2],recorded,rtol=1e-11,atol=1e-18)
summary={}
for k,label in enumerate(('uniform128','uniform256','compiled','birth_patch','following_patch')):
    residual=forces[:,k]-forces[:,1]
    delta=impulses[:,k]-impulses[:,1]
    summary[label]=dict(max_force_relative=max(norm(residual,axis=1)/norm(forces[:,1],axis=1)),
                        interval_relative=(norm(delta,axis=1)/norm(impulses[:,1],axis=1)).tolist(),
                        integrated_relative=norm(delta.sum(0))/norm(impulses[:,1].sum(0)),
                        sum_kicks=impulses[:,k].sum(0).tolist())
print(json.dumps(dict(summary=summary,sizes=sizes,dt=timesteps,forces=forces.tolist()),
                 indent=2,allow_nan=False))
