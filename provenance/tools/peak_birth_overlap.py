"""Intersect two spatial birth masks at native leaf resolution, before physical cuts."""
import json
import sys
from pathlib import Path
import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS,grid_parent_coordinates,cell_keys

def eligible(d,t):
    return t>.5*d

def intersect(keys,density,parts):
    assert np.all(np.diff(keys)>0) and len(keys)>0 and len(keys)==len(density)
    total=common=count=0
    mass=shared=0.
    eighths=np.zeros(len(keys),np.int16)
    for level,parents,rho in parts:
        units=8 if level==14 else 1
        assert level in (14,15) and len(parents)==len(rho)
        j=np.searchsorted(keys,parents)
        hit=keys[np.minimum(j,len(keys)-1)]==parents
        np.add.at(eighths,j[hit],units)
        count+=len(j)
        total+=len(j)*units
        common+=int(hit.sum())*units
        mass+=rho.sum()*units
        shared+=rho[hit].sum()*units
    assert 0<total and eighths.max()<=8 and eighths.sum()==common
    return dict(q_cells=len(keys),lcdm_cells=count,shared_in_L14_units=common/8,
                q_partial_cells=int(sum_count(eighths)),lcdm_in_L14_units=total/8,
                volume_jaccard=common/(8*len(keys)+total-common),
                q_volume_fraction=common/(8*len(keys)),lcdm_volume_fraction=common/total,
                q_mass_fraction=float(density@eighths/(8*density.sum())),
                lcdm_mass_fraction=float(shared/mass))

def sum_count(eighths):
    return np.count_nonzero((eighths>0)&(eighths<8))

def scan(branch,summary):
    slot=19 if branch=='q' else 18
    end=14 if branch=='q' else 15
    config=Path(branch,'effective.nml').read_text()
    for value in [f'levelmax={end}','rar_birth_level=14','rar_birth_cut=0.5','slope_type=1',
                  'rar_composite_birth=.true.' if branch=='q' else 'rar_adaptive_birth=.true.']:
        assert value in {line.strip() for line in config.splitlines()},value
    with h5py.File(Path(branch,'output_00001/data_00001.h5')) as h:
        def attr(k):return np.asarray(h['header'].attrs[k]).item()
        np.testing.assert_allclose(attr('aexp'),.01007596192292711,rtol=1e-10,atol=0)
        np.testing.assert_allclose([attr('boxlen_ini'),attr('h0'),attr('omega_b'),attr('omega_m')],
            [100,67.36,.0493017,.0493017 if branch=='q' else .315],rtol=1e-6)
        summary['aexp']=attr('aexp')
        tag=passed=gas=volume=0.
        levels={}
        for l in range(8,end+1):
            name=f'level_{l}'
            if name not in h['amr']:continue
            a=h['amr'][name]
            u=h['hydro'][name]
            cells=valid=0
            for first in range(0,len(a['xg_1']),65536):
                sl=slice(first,first+65536)
                block=slice(first*8,sl.stop*8)
                ix=np.flatnonzero(a['son_flag'][block]==0)
                if not len(ix):continue
                cells+=len(ix)
                d=u['uold_1'][block][ix].astype(float)
                t=u[f'uold_{slot}'][block][ix].astype(float)
                assert np.isfinite(d).all() and d.min()>0 and np.isfinite(t).all()
                volume+=len(d)/8**l
                gas+=d.sum()/8**l
                tag+=t.sum()/8**l
                if l<14:continue
                use=eligible(d,t)
                if not use.any():continue
                valid+=int(use.sum())
                passed+=t[use].sum()/8**l
                parent=grid_parent_coordinates(np.column_stack([a[f'xg_{k}'][sl] for k in (1,2,3)]),l)
                rows=ix[use]
                xyz=2*parent[rows//8]+CHILD_BITS[rows%8]
                yield l,cell_keys(xyz//(2**(l-14)),2**14),d[use]
            levels[l]=dict(leaves=cells,allowed=valid)
        assert volume==1 and tag>0
        np.testing.assert_allclose(gas,attr('omega_b')/attr('omega_m'),rtol=1e-5)
        summary.update(levels=levels,tag_per_gas_mass=tag/gas,fraction_tag_inside=passed/tag)

np.testing.assert_array_equal(eligible(np.array([1.,2.,4.]),np.array([.49,1.,2.1])),[False,False,True])
test=intersect(np.array([1,3,7]),np.array([1.,2.,4.]),
    [(14,np.array([1,9]),np.array([2.,1.])),(15,np.array([3,3,2,3,3]),np.ones(5))])
np.testing.assert_allclose([test['volume_jaccard'],test['q_mass_fraction'],test['lcdm_mass_fraction']],
                           [12/33,16/56,20/29])
assert test['q_partial_cells']==1
if sys.argv[1:] == ['test']:
    print(json.dumps(test,indent=2))
else:
    out={'q':{},'l':{}}
    blocks=list(scan('q',out['q']))
    key=np.concatenate([row[1] for row in blocks])
    rho=np.concatenate([row[2] for row in blocks])
    del blocks
    order=np.argsort(key)
    out['intersection']=intersect(key[order],rho[order],scan('l',out['l']))
    np.testing.assert_allclose(out['q']['aexp'],out['l']['aexp'],rtol=1e-10,atol=0)
    print(json.dumps(out,allow_nan=False,indent=2))
