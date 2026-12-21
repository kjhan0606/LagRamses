"""Trace equal-mass CDM arrivals in the frozen tracer footprints to their initial cells."""
import csv
import json
from pathlib import Path

import numpy as np
from peak_idtrace import CENTRE, N, d2, grid, periodic, read

foot = np.load('endpoints.npz',allow_pickle=False)
end,meta = read('end',False)
voxel = np.floor(end).astype(np.int32)
del end
coords = {name:foot[name+'_xyz'] for name in ('q90','l90')}
flags=np.zeros((N,)*3,dtype=np.uint8)
for n,pts in enumerate(coords.values()):
    flags[tuple(pts.T)] |= 1<<n
member = flags[tuple(voxel.T)]
# Use the entire previously audited radius-12 footprint as an ID/coordinate control.
control = d2(voxel)<=144
chosen = np.flatnonzero(control | (member!=0))
flags,control = member[chosen],control[chosen]
endpoint = voxel[chosen]
del member,voxel
ref = np.genfromtxt('reference.csv',delimiter=',',names=True,dtype=np.int64)
np.testing.assert_array_equal(chosen[control]+1,ref['particle_id'])
np.testing.assert_array_equal(endpoint[control],np.column_stack([ref[k] for k in ('fx','fy','fz')]))
start,initial = read('start',True)
assert meta['particle_mass_box']==initial['particle_mass_box']
x = start[chosen]
del start
fields = []
for axis in 'xyz':
    delta,offset = grid(Path('start/ic8/ic_posc'+axis),99,8,box_mpc_h=100.)
    assert not offset.any()
    fields.append((delta.astype(float)/initial['box']).astype(np.float32)*N)

def displacement(i):
    return np.column_stack([a[tuple(i.T[::-1])] for a in fields])

pos = np.floor(x).astype(int)
for _ in range(8):
    new=np.floor(x-displacement(pos)).astype(int)%N
    if np.array_equal(pos,new):
        break
    pos=new
assert np.max(abs(periodic(x-pos-.5-displacement(pos))))<1e-6
np.testing.assert_array_equal(pos[control],np.column_stack([ref[k] for k in ('ix','iy','iz')]))
assert len(np.unique(pos,axis=0))==len(pos)
d = ((pos-CENTRE+N//2)%N)-N//2
d2_source = (d*d).sum(axis=1)
inner,outer = d2_source<=144,d2_source<=576
mz=(d[:,2]<0)&(-d[:,2]>=abs(d).max(axis=1))
strict=(d[:,2]<0)&(-d[:,2]>abs(d[:,:2]).max(axis=1))
initial_mask = {'sphere12':inner,'sphere24':outer,'inclusive':inner|(outer&mz),
                'strict':inner|(outer&strict)}
out=[]
for name,mask in [('q90',(flags&1)!=0),('l90',(flags&2)!=0),('union',flags!=0)]:
    a=d2_source[mask]
    n=len(a)
    assert n>0
    rr=np.sort(a)
    row=dict(endpoint=name,count=n,initial_r90=float(np.sqrt(rr[int(np.ceil(.90*n))-1])),
             max_origin_cells=float(np.sqrt(a.max())))
    row.update({k:int((v&mask).sum()) for k,v in initial_mask.items()})
    out.append(row)
with open('coverage.csv','x') as stream:
    w=csv.DictWriter(stream,fieldnames=out[0],lineterminator='\n')
    w.writeheader()
    w.writerows(out)
use=flags!=0
np.savez_compressed('sources.npz',particle_id=chosen[use]+1,initial_xyz=pos[use].astype('i2'),
                    final_xyz=endpoint[use].astype('i2'),membership=flags[use])
print(json.dumps(dict(control_ids=len(ref),unique_sources=int(use.sum()),mass_box=meta['particle_mass_box'])))
