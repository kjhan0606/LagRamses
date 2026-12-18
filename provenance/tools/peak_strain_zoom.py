"""Measure physical gas contraction in the inner zoom on registered spheres."""
import json
import sys
from pathlib import Path
import h5py
import numpy as np
from scipy.spatial import cKDTree
from peak_strain import moments
from peak_gas_motion import project,norm2
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS,grid_parent_coordinates
from ramses_snapshot_units import physical_units,M_PER_KPC

mode=sys.argv[1]
assert mode in ('parent','zoom','qzoom','early')
target=json.loads(Path('target.json').read_text())
assert target['site']=='l_PP'
parent=mode=='parent'
L=8 if parent else 14
n=2**L
centre=(np.array(target['original_xyz'])+.5)/256 if parent else np.array(target['shifted_box'])
centres=np.zeros((1,3)) if parent else (np.indices((7,)*3).reshape(3,-1).T-3)*16
radii=(2,4) if parent else (8,16)
path=Path('run/output_00001/data_00001.h5')
chunks=[]
with h5py.File(path) as h:
    def attr(k):
        return np.asarray(h['header'].attrs[k]).item()
    a,box,h0,om=map(attr,('aexp','boxlen_ini','h0','omega_m'))
    if mode=='early':
        np.testing.assert_allclose(a,.01007596192292711,rtol=1e-10,atol=0)
    elif mode!='qzoom':
        np.testing.assert_allclose(a,.020007157295234,rtol=1e-10,atol=0)
    else:
        assert attr('nstep_coarse')==8
    np.testing.assert_allclose([om,h0,box],[.0493017 if mode=='qzoom' else .315,67.36,100],rtol=1e-6)
    units=physical_units(path,a,box,h0,om)
    dx=units.box_kpc/n
    H=h0*np.sqrt(om/a**3+1-om)/1000
    for level in range(8,attr('nlevelmax')+1):
        key=f'level_{level}'
        if key not in h['amr']:continue
        grid=h['amr'][key]
        size=2.**(L-level)
        for start in range(0,len(grid['xg_1']),32768):
            sl=slice(start,start+32768)
            block=slice(start*8,sl.stop*8)
            base=grid_parent_coordinates(np.column_stack([grid[f'xg_{i}'][sl] for i in (1,2,3)]),level)
            g,k=np.where(grid['son_flag'][block].reshape(-1,8)==0)
            x=((base[g]*2+CHILD_BITS[k]+.5)*size-centre*n+n/2)%n-n/2
            keep=(abs(x)<=centres.max()+max(radii)+size).all(1)
            if not keep.any():continue
            rows=(8*g+k)[keep]
            fields=[h['hydro'][key][f'uold_{i}'][block][rows] for i in range(1,5)]
            chunks.append(np.column_stack([x[keep],np.full(len(rows),size),*fields]))
cells=np.vstack(chunks)
del chunks
assert np.isfinite(cells).all() and cells[:,4].min()>0
tree=cKDTree(cells[:,:3])
report=dict(mode=mode,aexp=a,dx=dx,H=H)
rows=[]
for R in radii:
    block=[]
    for c in centres:
        # Reject a sphere if any coarser cell intersects its support.
        nearby=tree.query_ball_point(c,R+.87*cells[:,3].max())
        z=cells[nearby]
        dist2=norm2(np.maximum(abs(z[:,:3]-c)-z[:,3,None]/2,0))
        if np.any((z[:,3]>1)&(dist2<R**2)):
            continue
        z=z[norm2(z[:,:3]-c)<R**2]
        delta=z[:,:3]-c
        w=(1-norm2(delta)/R**2)**3
        volume=w@z[:,3]**3
        if not parent:
            # Integral of (1-r^2/R^2)^3 is 64*pi*R^3/315.
            np.testing.assert_allclose(volume,64*np.pi*R**3/315,rtol=1.e-3)
        x=delta[None,:,:]*dx
        v=z[None,:,5:]/z[None,:,4,None]*(units.box_kpc*M_PER_KPC/units.time_seconds/1000)
        m=(w*z[:,3]**3*z[:,4])[None,:]
        metric=moments(x,v,m,H)[0]
        motion=project(x,v,m)[0]
        np.testing.assert_allclose(motion[3],metric[5],atol=1.e-10)
        if parent and R==2:
            np.testing.assert_allclose(metric,np.load('reference.npy',allow_pickle=False)[11234],rtol=1.e-10)
        block.append(metric)
        rows.append([*c,R,len(z),*metric,motion[2],motion[4]])
    if not block:
        raise ValueError('No registered aperture is covered at the required resolution')
    t=np.stack(block)
    report[str(R)]=dict(n=len(block),excluded=len(centres)-len(block),min_rate=t[:,0].min(),
        median_rate=np.median(t[:,0]),n_inward=int(sum(t[:,0]<0)),min_eigen=t[:,1].min(),
        axes=np.bincount((t[:,1:4]<0).sum(1),minlength=4).tolist())
np.savetxt('sites.tsv',rows,delimiter='\t',header='x y z radius cells rate eig1 eig2 eig3 trace_over_3 inward_kms rotation_fraction contraction_fraction')
print(json.dumps(report,indent=2,allow_nan=False))
