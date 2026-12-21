"""Check connectivity and tracer dilution in the densest endpoint tracer cells."""
import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.ndimage import generate_binary_structure, label
from lcdm_g205_spatial_refinement_z49 import cell_keys, grid_parent_coordinates

center = np.array([15,226,88])
side = 49
xyz = (np.indices((side,)*3).reshape(3,-1).T - side//2 + center)%256
prior = json.loads(Path('alignment.json').read_text())

def read(branch):
    with h5py.File(Path(branch)/'output_00001/data_00001.h5') as f:
        grid = f['amr/level_8']
        coords = np.column_stack([grid[f'xg_{i}'][:] for i in (1,2,3)])
        ids = cell_keys(grid_parent_coordinates(coords,8),128)
        assert np.all(np.bincount(ids,minlength=128**3)==1)
        inverse = np.empty(len(ids),dtype=int)
        inverse[ids] = np.arange(len(ids))
        idx = 8*inverse[cell_keys(xyz//2,128)]+(xyz%2)@np.array([1,2,4])
        full = f['hydro/level_8/uold_18'][:].astype(float)
        total = full.sum()
        tag = full[idx]
        gas = f['hydro/level_8/uold_1'][:][idx]
    assert np.isfinite(gas).all() and (gas>0).all() and (tag>=0).all()
    info = json.loads((Path(branch)/'summary.json').read_text())
    np.testing.assert_allclose(total/256**3,info['final_mass'],rtol=1e-10)
    return tag/total,tag,gas

fields = {b:read(b) for b in ('q','l')}
np.testing.assert_allclose(np.minimum(fields['q'][0],fields['l'][0]).sum(),prior['actual'],rtol=1e-11)
out = []
for branch,other in [('q','l'),('l','q')]:
    frac,tag,gas = fields[branch]
    ranked = np.argsort(-frac,kind='stable')
    for p in (.5,.9,.99):
        n = int(np.searchsorted(np.cumsum(frac[ranked]),p))+1
        assert n==prior['cells_per_model'][str(p)][int(branch=='l')]
        chosen = ranked[:n]
        assert frac[ranked[n-1]]>frac[ranked[n]]
        cross = fields[other][0][chosen].sum()
        mask = np.zeros(side**3,dtype=bool)
        mask[chosen] = True
        mask = mask.reshape((side,)*3)
        # No selected cell touches the cut, including across the x-periodic seam.
        for axis in range(3):
            assert not np.take(mask,[0,-1],axis=axis).any()
        for connectivity in (1,3):
            cc,num = label(mask,generate_binary_structure(3,connectivity))
            membership = cc.ravel()[chosen]
            component_mass = np.bincount(membership,weights=frac[chosen])
            major = chosen[membership==np.argmax(component_mass)]
            assert np.isclose(component_mass.sum(),frac[chosen].sum())
            out.append(dict(model=branch,fraction=p,cells=n,other_patch_fraction=cross,
                            selected_gas_from_patch=tag[chosen].sum()/gas[chosen].sum(),
                            neighbours={1:6,3:26}[connectivity],components=int(num),
                            main_cells=len(major),main_fraction_of_patch=frac[major].sum(),
                            main_gas_from_patch=tag[major].sum()/gas[major].sum()))
with open('regions.csv','x') as out_file:
    writer=csv.DictWriter(out_file,fieldnames=out[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(out)
