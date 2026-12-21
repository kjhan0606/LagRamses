"""Estimate the initial radii and angular sector supplying two frozen endpoint masks."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import cell_keys, grid_parent_coordinates
from peak_radial_capture import bounds

def read_at(branch, xyz, radius, sector):
    origin = json.loads(Path(branch,'origin.json').read_text())
    summary = json.loads(Path(branch,'summary.json').read_text())
    assert origin['centre']==[15,226,88] and origin['radius']==radius and origin.get('sector')==sector
    assert summary['branch']=='q' and summary['steps']==1448
    assert summary['max_mass_drift']<1e-8 and summary['negative_mass_ratio']+summary['excess_mass_ratio']<1e-6
    with h5py.File(Path(branch,'output_00001/data_00001.h5')) as f:
        np.testing.assert_allclose(f['header'].attrs['aexp'],.10003091600664463,rtol=1e-10)
        mesh=f['amr/level_8']
        assert not mesh['son_flag'][:].any()
        centres=np.column_stack([mesh[f'xg_{i}'][:] for i in (1,2,3)])
        keys=cell_keys(grid_parent_coordinates(centres,8),128)
        assert len(keys)==128**3 and np.all(np.bincount(keys,minlength=128**3)==1)
        idx=np.argsort(keys)[cell_keys(xyz//2,128)]*8 + (xyz%2)@np.array([1,2,4])
        g,t=[f[f'hydro/level_8/uold_{slot}'][:][idx] for slot in (1,18)]
    assert np.isfinite(g).all() and np.isfinite(t).all() and g.min()>0
    return g,t

def main(mode):
    saved=np.load('endpoints.npz',allow_pickle=False)
    geom=json.loads(Path('geometry.json').read_text())
    names=['q90','l90']
    xyz=np.vstack([saved[s+'_xyz'] for s in names])
    gas,tag=read_at('r12',xyz,12,None)
    np.testing.assert_array_equal(gas,np.concatenate([saved[s+'_q_gas'] for s in names]))
    np.testing.assert_array_equal(tag,np.concatenate([saved[s+'_q_tag'] for s in names]))
    h,t=(gas,tag) if mode=='baseline' else read_at('r24',xyz,24,None)
    if mode=='joint':
        j,k=read_at('minus_z',xyz,12,'-z')
    result={}
    for name,idx in zip(names,np.split(np.arange(len(xyz)),[len(saved['q90_xyz'])])):
        g=gas[idx]
        weights=g/g.sum()
        a=tag[idx]/g
        base=np.average(a,weights=g)
        row=dict(cells=len(idx),endpoint_gas_in_box=g.sum()/256**3,r12=base,
                 required_additional_fraction=max(0.,.9-base))
        b=t[idx]/h[idx]
        if mode!='baseline':
            row.update(r24=weights@b,r24_own=t[idx].sum()/h[idx].sum(),shell_12_to_24=weights@(b-a),
                       exterior_r24=weights@(1-b),reversed_nesting=weights@np.maximum(a-b,0),
                       radius24_gas_relative_L1=np.abs(h[idx]-g).sum()/g.sum())
        if mode=='joint':
            c=k[idx]/j[idx]
            row.update(exterior_minus_z=weights@c,sector_gas_relative_L1=np.abs(j[idx]-g).sum()/g.sum())
            row['sector_bounds']={}
            for err in (0.,1e-4,1e-3):
                lo,hi,bad=bounds(a,b,c,err)
                low,high=weights@lo,weights@hi
                budget=row['endpoint_gas_in_box']
                row['sector_bounds'][str(err)]=dict(split=[low,high],
                     inclusive=[low,min(1.,high+geom['unassigned_tie_mass']/budget)],
                     strict=[max(0.,low-geom['assigned_tie_mass']/budget),high],
                     incompatible_gas=weights@bad)
        result[name]=row
    return result
if __name__=='__main__':
    mode,=sys.argv[1:]
    assert mode in ('baseline','joint')
    print(json.dumps(main(mode),allow_nan=False,indent=2))
