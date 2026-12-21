"""Freeze endpoint cells and bound the additional initial gas needed for each set."""
import csv
import json
import runpy
from pathlib import Path

import numpy as np
from scipy.io import FortranFile
from lcdm_g434_trace_density import grid

state = runpy.run_path('region_analysis.py')
assert Path('regions.csv').read_bytes()==Path('expected.csv').read_bytes()
xyz = state['xyz']
center = state['center']
fields = state['fields']
n = 256
daxis = (np.arange(n)[:,None]-center+n//2)%n-n//2
r2 = (daxis[:,0,None,None]**2+daxis[None,:,1,None]**2+daxis[None,None,:,2]**2).astype(np.int32)
sphere = r2<=144
assert sphere.sum()==7153
cell_sets = {}
for model,num in [('q',64),('l',5389)]:
    frac = fields[model][0]
    rank = np.argsort(-frac,kind='stable')
    cell_sets[model] = rank[:num]
    assert frac[rank[:num]].sum()>=.9 and frac[rank[:num-1]].sum()<.9
    assert frac[rank[num-1]]>frac[rank[num]]

frozen = {}
rows = []
for b,om in [('q',.0493017),('l',.315)]:
    path = Path(b,'ic8/ic_deltab')
    delta,off = grid(path,99,8,box_mpc_h=100.,omega_m=om)
    with FortranFile(path,'r') as stream:
        header = stream.read_record(np.uint8)[12:].view('<f4').astype(float)
    baryon_fraction = header[8]/header[5]
    np.testing.assert_allclose(baryon_fraction,.0493017/om,rtol=1.e-7)
    assert not off.any()
    initial = 1.+delta.T.astype(float)
    assert initial.min()>0
    src = json.loads(Path(b+'/origin.json').read_text())
    np.testing.assert_allclose(initial[sphere].sum()*baryon_fraction/n**3,src['predicted_mass'],rtol=1.e-11)
    # A best-case mass budget allows every atom of every added cell to arrive.
    # Sort once over the full exterior; shell sums independently bound a concentric expansion.
    exterior_masses = np.sort(initial[~sphere])[::-1].cumsum()
    shell = np.bincount(r2[~sphere],weights=initial[~sphere])
    shell = shell.cumsum()
    for owner,idx in cell_sets.items():
        name=owner+'90'
        frac,tag,gas = fields[b]
        gas_mass = gas[idx].sum()/baryon_fraction
        tagged = tag[idx].sum()/baryon_fraction
        needed = max(0.,.9*gas_mass-tagged)
        cells = int(np.searchsorted(exterior_masses,needed)+1) if needed>0 else 0
        rr = int(np.searchsorted(shell,needed)) if needed>0 else 144
        assert (cells==0 and needed==0) or (exterior_masses[cells-1]>=needed and (cells==1 or exterior_masses[cells-2]<needed))
        rows.append(dict(endpoint=name,model=b,cells=len(idx),gas_mean_cell_units=gas_mass,
                         from_r12=tagged/gas_mass,extra_fraction=needed/gas_mass,
                         extra_mass_mean_cell_units=needed,min_added_initial_cells=cells,
                         min_spherical_radius=np.sqrt(rr),initial_sphere_cells=int((r2<=rr).sum())))
        frozen[name+'_xyz'] = xyz[idx]
        frozen[name+'_'+b+'_gas'] = gas[idx]
        frozen[name+'_'+b+'_tag'] = tag[idx]
with open('budget.csv','x') as stream:
    w=csv.DictWriter(stream,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
np.savez_compressed('endpoints.npz',**frozen)
