"""Register seed-zero diagnostic centres before inspecting evolved fields."""
import csv, hashlib, json, struct
from pathlib import Path
import numpy as np
from scipy.io import FortranFile

N=256
sites=np.load('sites.npz',allow_pickle=False)
motion=np.load('motion.npz',allow_pickle=False)
rows=[]
counts={}
for group,size in [('q',54),('l',13610),('random',8192)]:
    xyz=sites[group]
    assert xyz.shape==(size,3) and np.issubdtype(xyz.dtype,np.integer)
    assert len(np.unique(np.ravel_multi_index(xyz.T,(N,)*3)))==size
    q,l=(motion[group+'_'+m][:,1] for m in 'ql')
    assert np.isfinite([q,l]).all() and (q*l!=0).all()
    for i,(x,y,z) in enumerate(xyz.tolist()):
        key=group+'_'+('P' if q[i]>0 else 'M')+('P' if l[i]>0 else 'M')
        counts[key]=counts.get(key,0)+1
        token=f'parent1772889:{group}:{x},{y},{z}'
        rows.append((key,hashlib.sha256(token.encode()).hexdigest(),i,x,y,z,q[i],l[i]))
assert {k:v for k,v in counts.items() if not k.startswith('random')}==dict(
    q_PP=14,q_PM=16,q_MP=7,q_MM=17,l_PP=6743,l_MP=6867)
rank={}
catalog=[]
for key,_,i,x,y,z,q,l in sorted(rows):
    rank[key]=rank.get(key,0)+1
    center=[(a+.5)/N for a in (x,y,z)]
    assert [int(c*N) for c in center]==[x,y,z]
    catalog.append([key,rank[key],i,x,y,z,*center,q,l])
pilot=[r for r in catalog if r[1]==1 and not r[0].startswith('random')]
assert len(pilot)==len(set(tuple(r[3:6]) for r in pilot))==6
header='sample_signs rank source_index ix iy iz x_box y_box z_box q_per_myr l_per_myr'.split()
for name,data in [('catalog',catalog),('pilot',pilot)]:
    with open(name+'.tsv','x') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(header)
        writer.writerows(data)
# Cross-check the on-disk x-fastest convention with independent sequential reads.
record=4*N*N
probe={}
for model in 'ql':
    path=Path('music')/model/'ics/level_008/ic_deltab'
    with FortranFile(path,'r') as stream, path.open('rb') as raw:
        h=stream.read_record(np.uint8)
        assert h.size==48 and tuple(h[:12].view('<i4'))==(N,)*3
        dx,x0,y0,z0,a,om,ol,h0,ob=map(float,h[12:].view('<f4'))
        np.testing.assert_allclose([x0,y0,z0,a,N*dx*h0/100],[0,0,0,.01,100],rtol=2e-6)
        if model=='q':
            geom=(dx,x0,y0,z0,a,h0)
        else:
            assert geom==(dx,x0,y0,z0,a,h0)
        probe[model]={}
        for z in range(N):
            plane=stream.read_reals('<f4').reshape(N,N)
            for key,_,i,x,y,k,*rest in pilot:
                if k!=z: continue
                raw.seek(56+z*(record+8)+4+4*(y*N+x))
                value=struct.unpack('<f',raw.read(4))[0]
                assert np.isfinite(value) and value==float(plane[y,x])
                probe[model][key]=value
        assert len(probe[model])==6
print(json.dumps(dict(counts=counts,geometry_mpc_a_H0=geom,pilot_gas_contrast=probe),indent=2,allow_nan=False))
