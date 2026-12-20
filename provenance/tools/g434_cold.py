"""Compare the native transport options around the first failing Group 434 leaf."""
import csv
import json
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np

sys.path.insert(0, ".")
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates, CHILD_BITS

center = np.array(json.loads(Path('mesh.json').read_text())['cell_xyz'])
assert tuple(center) == (1920,2036,1914)
# The measured cell is the lower corner of its oct. Include the two-cell
# halo required for each MUSCL call and skip all incomplete stencils.
cube = np.full((36,36,36,21),np.nan)
with h5py.File(sys.argv[1],'r') as h:
    assert h['header'].attrs['nstep_coarse'].item()==276
    amr, hydro, grav = [h[key]['level_12'] for key in ('amr','hydro','gravity')]
    arrays = [hydro[f'uold_{j}'] for j in range(1,19)] + [grav[f'f_{j}'] for j in range(1,4)]
    for start in range(0,len(amr['xg_1']),65536):
        sl = slice(start,start+65536)
        pos = np.column_stack([amr[f'xg_{j}'][sl] for j in range(1,4)])
        base = 2*grid_parent_coordinates(pos,12)-center+18
        use = np.flatnonzero(((base>=0)&(base<36)).all(axis=1))
        if not use.size:
            continue
        indices = (base[use,None,:]+CHILD_BITS).reshape(-1,3)
        ids = (8*use[:,None]+np.arange(8)).ravel()
        slab = slice(start*8,(start+len(pos))*8)
        leaves = amr['son_flag'][slab][ids]==0
        coords = tuple(indices[leaves].T)
        assert np.isnan(cube[coords]).all()
        block = np.column_stack([a[slab][ids[leaves]] for a in arrays])
        assert np.isfinite(block).all()
        cube[coords] = block

blocks = []
with open('stencils.bin','xb') as out:
    np.array([0],dtype=np.int32).tofile(out)
    for idx in np.ndindex((16,)*3):
        sub = cube[tuple(slice(2*j,2*j+6) for j in idx)]
        if np.isfinite(sub).all():
            blocks.append(idx)
            sub.ravel(order='F').tofile(out)
    out.seek(0)
    np.array([len(blocks)],dtype=np.int32).tofile(out)
pick = blocks.index((8,8,8))
xyz = 2*np.array(blocks)[:,None,:]+2+CHILD_BITS
old = cube[tuple(xyz.reshape(-1,3).T)][:,:5].reshape(-1,8,5)
subprocess.run(['./driver'],check=True)
raw = np.fromfile('increments.bin').reshape(len(blocks),2,4,160)
assert np.isfinite(raw).all()
du = raw[:,:,:,:40].reshape(len(blocks),2,4,8,5)
# [oct, time, method, direction, tangential indices, left/right, component]
faces = raw[:,:,:,40:].reshape(len(blocks),2,4,3,4,2,5)
net = (faces[...,0,:]-faces[...,1,:]).sum(axis=(3,4))
scale = abs(faces).sum(axis=(3,4,5))
assert (abs(net-du.sum(axis=3))<=2e-13*np.maximum(scale,1e-40)).all()
lookup = {p:j for j,p in enumerate(blocks)}
pairs = 0
for axis in range(3):
    near = [(i,lookup[tuple(x)]) for i,x in enumerate(np.array(blocks)+np.eye(3,dtype=int)[axis])
            if tuple(x) in lookup]
    if near:
        i,j = np.array(near).T
        np.testing.assert_array_equal(faces[i,:,:,axis,:,1,:],faces[j,:,:,axis,:,0,:])
        pairs += 4*len(near)
assert pairs>0

def energy(a):
    assert np.isfinite(a).all() and a[...,0].min()>0
    return a[...,4] - .5*np.sum(a[...,1:4]**2,axis=-1)/a[...,0]

def velocity(a):
    return a[...,1:4]/a[...,0,None]

def norm(a):
    return np.linalg.norm(a.ravel())

before = energy(old)
assert before.min()>0
table = np.loadtxt('reference.txt',skiprows=1)
results = []
for t,dt in enumerate((.085,.0425)):
    states = [old+du[:,t,m] for m in range(4)]
    for m,name in enumerate(('HLLC2','HLLC1','LLF1','LLF9')):
        state = states[m]
        after = energy(state)
        if m<2:
            ref, = table[(table[:,0]==1)&(table[:,1]==2-m)&(table[:,2]==2**t)]
            np.testing.assert_allclose([before[pick,0],after[pick,0]],ref[4:6],rtol=1e-12,atol=0)
        base = max(0,m-1)
        delta = after-before
        dv = velocity(state)-velocity(old)
        d0 = velocity(states[base])-velocity(old)
        results.append(dict(method=name,dt=dt,cells=before.size,target_internal=after[pick,0],
                            target_loss_fraction=-delta[pick,0]/before[pick,0],
                            target_density_fraction=state[pick,0,0]/old[pick,0,0]-1,
                            target_minimum=bool(after[pick,0]==after.min()),
                            nonpositive=int((after<=0).sum()),min_ratio=(after/before).min(),
                            thermal_fraction=delta.sum()/before.sum(),
                            reference=('HLLC2','HLLC1','LLF1')[base],
                            velocity_change_over_increment=norm(dv-d0)/norm(d0),
                            density_change_over_increment=norm(du[:,t,m,:,0]-du[:,t,base,:,0])/norm(du[:,t,base,:,0]),
                            velocity_change_over_state=norm(dv-d0)/norm(velocity(old)),
                            thermal_change_over_state=norm(after-energy(states[base]))/norm(before)))
with open("response.csv","x") as f:
    out = csv.DictWriter(f,fieldnames=list(results[0]),lineterminator="\n")
    out.writeheader()
    out.writerows(results)
report = dict(full_oct_count=4096,usable_oct_count=len(blocks),matched_faces_per_method=pairs,
              target_initial_energy=before[pick,0],minimum_initial_energy=before.min(),
              scope="Single updates only. No boundary interpolation, source kicks or cooling.")
Path("coverage.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
