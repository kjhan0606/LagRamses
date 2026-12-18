"""Compare restricted native QUMOND vectors with a solve on restricted gas."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS,grid_parent_coordinates
from peak_uniform_force import forces

mode=sys.argv[1]
target=json.loads(Path('target.json').read_text())
center=np.asarray(target['original_xyz'])
if mode in ('zoom','segment'):
    center=(center+target['shift_xyz'])%256
assert mode in ('parent','zoom','segment') and target['site']=='l_PP'
n=256
mass=np.zeros(n**3)
vol=np.zeros_like(mass)
acc=np.zeros((3,n**3))
native=np.full_like(acc,np.nan)
dump = '00002' if mode=='segment' else '00001'
with h5py.File(f'run/output_{dump}/data_{dump}.h5') as h:
    def attr(k):
        return np.asarray(h['header'].attrs[k]).item()
    a,om,ob,h0,box=[attr(k) for k in ('aexp','omega_m','omega_b','h0','boxlen_ini')]
    np.testing.assert_allclose([om,ob,h0,box],[.0493017,.0493017,67.36,100],rtol=1e-6)
    assert attr('nstep_coarse')=={'zoom':8, 'parent':621, 'segment':160}[mode]
    for level in range(8,attr('nlevelmax')+1):
        key=f'level_{level}'
        if key not in h['amr']: continue
        amr=h['amr'][key]
        for first in range(0,len(amr['xg_1']),32768):
            sl=slice(first,first+32768)
            block=slice(first*8,sl.stop*8)
            grid=grid_parent_coordinates(np.column_stack([amr[f'xg_{i}'][sl] for i in (1,2,3)]),level)
            x=(grid[:,None,:]*2+CHILD_BITS).reshape(-1,3)//2**(level-8)
            pos=np.ravel_multi_index(x.T,(n,)*3)
            keep=amr['son_flag'][block]==0
            idx=pos[keep]
            w=8.**(8-level)
            np.add.at(vol,idx,w)
            np.add.at(mass,idx,w*h['hydro'][key]['uold_1'][block][keep])
            for i in range(3):
                f=h['gravity'][key][f'f_{i+1}'][block]
                np.add.at(acc[i],idx,w*f[keep])
                if level==8:
                    native[i,pos]=f
assert np.all(vol==1) and np.isfinite(native).all() and np.all(mass>0)
np.testing.assert_allclose(mass.mean(),1.,rtol=1e-6)
restriction_error=np.linalg.norm(acc-native)/np.linalg.norm(acc)
assert restriction_error<1e-9, restriction_error
del native,vol
acc=acc.reshape((3,n,n,n))
unit=a*box/(h0/100)*3.08e24/(a*a*3.08e24/(h0*1e5))**2/100
rhs=1.5*om*a*(mass.reshape((n,)*3)-mass.mean())
gn,gq,en,eq=forces(rhs,1.2e-10/unit)
def compare(x,y):
    # Project the native field onto the coarse vector pattern. Any
    # orthogonal component survives even after a scalar rescaling.
    scale = np.vdot(x,y)/np.vdot(y,y)
    orth = np.linalg.norm(x-scale*y)/np.linalg.norm(y)
    gap = np.linalg.norm(x-y)/np.linalg.norm(y)
    np.testing.assert_allclose(gap,np.hypot(scale-1,orth),atol=1e-13,rtol=1e-10)
    return dict(best_scale=scale,orthogonal_relative=orth,native_rms_ms2=np.linalg.norm(x)*unit/np.sqrt(x.size/3),
                coarse_rms_ms2=np.linalg.norm(y)*unit/np.sqrt(y.size/3),
                relative_difference=gap,
                cosine=np.vdot(x,y)/(np.linalg.norm(x)*np.linalg.norm(y)))
out=dict(mode=mode,aexp=a,restriction_error=restriction_error,poisson_residuals=[en,eq],
         box=compare(acc,gq),center=center.tolist())
for r in (2,4):
    off=np.indices((2*r+1,)*3).reshape(3,-1)-r
    ix=(slice(None),)+tuple((center[:,None]+off[:,(off**2).sum(0)<=r*r])%n)
    def relative(g):
        v=g[ix]
        return v-v.mean(1,keepdims=True)
    out[str(r)]=compare(relative(acc),relative(gq))
    out[str(r)]['coarse_q_over_n']=np.linalg.norm(relative(gq))/np.linalg.norm(relative(gn))
print(json.dumps(out,indent=2,allow_nan=False),flush=True)
if mode=='parent':
    for key in ('box','2','4'):
        assert out[key]['relative_difference']<1e-6
