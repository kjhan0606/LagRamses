"""Accumulate mass, position, velocity and their second moments per L8 cell."""
import json
import sys
from pathlib import Path
import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC

def measure(s):
    c = s[1:,1:]/s[0,0]-np.outer(s[0,1:],s[0,1:])/s[0,0]**2
    assert np.linalg.eigvalsh(c).min() > -1.e-8
    j = np.array([c[i,3+k]-c[k,3+i] for i,k in ((1,2),(2,0),(0,1))])
    rr = np.trace(c[:3,:3])
    vv = np.trace(c[3:,3:])
    inertia = np.eye(3)*rr-c[:3,:3]
    rot = j@np.linalg.solve(inertia,j)/vv
    inward = -np.trace(c[:3,3:])/np.sqrt(rr)
    radial = inward**2/vv
    assert rot>=0 and rot+radial<=1+1.e-10
    return dict(internal_rms_kms=np.sqrt(vv),specific_j_kpc_kms=np.linalg.norm(j),
                rotation_fraction=rot,inward_kms=inward,homologous_fraction=radial,
                remaining_fraction=1-rot-radial,j_vector=j.tolist())

def summarize(m):
    w = m[:,0,0]
    assert np.all(w>0)
    means = m[:,0,:]/w[:,None]
    coarse = (means.T*w)@means
    total = m.sum(0)
    within = total-coarse
    a,b = measure(total),measure(coarse)
    internal = np.trace(within[4:,4:])/w.sum()
    np.testing.assert_allclose(a['internal_rms_kms']**2,b['internal_rms_kms']**2+internal,rtol=1e-11)
    delta = np.array(a['j_vector'])-b['j_vector']
    assert internal>=-1.e-9
    return dict(full=a,centroid=b,internal_j_vector=delta.tolist(),internal_j_norm=np.linalg.norm(delta),
                internal_kinetic_fraction=internal/a['internal_rms_kms']**2)

mode = sys.argv[1]
meta = json.loads(Path('target.json').read_text())
assert meta['site']=='l_PP' and mode in ('zoom','parent')
center = np.asarray(meta['original_xyz'])
if mode=='zoom':
    center = (center+meta['shift_xyz'])%256
path = Path('run/output_00001/data_00001.h5')
data = np.zeros((9**3,7,7))
volume = np.zeros(9**3)
counts = {}
with h5py.File(path) as f:
    header=f['header'].attrs
    a,box,h0,om = [float(np.asarray(header[k]).item()) for k in ('aexp','boxlen_ini','h0','omega_m')]
    np.testing.assert_allclose([a,box,h0,om],[.020007157295234,100,67.36,.315],rtol=1e-7,atol=0)
    units=physical_units(path,a,box,h0,om)
    scale=units.box_kpc*M_PER_KPC/units.time_seconds/1000
    for level in range(8,int(np.asarray(header['nlevelmax']).item())+1):
        name=f'level_{level}'
        if name not in f['amr']:continue
        amr=f['amr'][name]
        n=2**(level-8)
        for start in range(0,len(amr['xg_1']),32768):
            sl=slice(start,start+32768)
            grids=grid_parent_coordinates(np.column_stack([amr[f'xg_{i}'][sl] for i in (1,2,3)]),level)
            block=slice(8*start,8*sl.stop)
            g,k=np.where(amr['son_flag'][block].reshape(-1,8)==0)
            ix=grids[g]*2+CHILD_BITS[k]
            off=(ix//n-center+128)%256-128
            use=(off**2).sum(1)<=16
            if not np.any(use):continue
            counts[level]=counts.get(level,0)+int(use.sum())
            index=np.ravel_multi_index((off[use]+4).T,(9,)*3)
            x=(off[use]+((ix[use]%n+.5)/n-.5))*units.box_kpc/256
            rows=(8*g+k)[use]
            gas=f['hydro'][name]
            rho,*mom=[gas[f'uold_{j}'][block][rows] for j in range(1,5)]
            assert np.all(rho>0)
            y=np.column_stack([np.ones(len(rows)),x,np.stack(mom,axis=1)*scale/rho[:,None]])
            volume+=np.bincount(index,minlength=len(data))/n**3
            for i in range(7):
                for j in range(i,7):
                    data[:,i,j]+=np.bincount(index,rho*y[:,i]*y[:,j],minlength=len(data))/n**3
                    data[:,j,i]=data[:,i,j]
r2=((np.indices((9,)*3)-4)**2).sum(0).ravel()
np.testing.assert_array_equal(volume,(r2<=16).astype(float))
out=dict(mode=mode,counts=counts)
ref=json.loads(Path('reference.json').read_text())['l']
for radius in (2,4):
    report=summarize(data[r2<=radius**2])
    parent=ref[f'pilot_{radius}']['by_site']['l_PP']
    if mode=='parent':
        for key,v in parent.items():
            np.testing.assert_allclose(report['full'][key],v,rtol=1e-10,atol=1e-13)
        assert report['internal_j_norm']<1e-10
    report['parent']=parent
    out[radius]=report
print(json.dumps(out,indent=2,allow_nan=False))
