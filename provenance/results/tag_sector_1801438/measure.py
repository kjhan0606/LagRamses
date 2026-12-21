"""Test necessary gas supply and measured CDM coverage for all unions of exterior sectors."""
import csv
import json
from pathlib import Path

import numpy as np
from lcdm_g434_trace_density import grid

cube,off=grid(Path('ic8/ic_deltab'),99,8,box_mpc_h=100.,omega_m=.0493017)
assert not off.any()
center=np.array([15,226,88])
v=np.indices((49,)*3).reshape(3,-1).T-24
r2=(v*v).sum(axis=1)
exterior=(r2>144)&(r2<=576)
v=v[exterior]
xyz=(center+v)%256
rho=1.+cube[tuple(xyz.T[::-1])].astype(float)
assert rho.min()>0
def memberships(v):
    mx=abs(v).max(axis=1)
    code=np.zeros(len(v),dtype=np.uint8)
    for i in range(3):
        for j,s in enumerate((-1,1)):
            code |= ((s*v[:,i]==mx).astype(np.uint8)<<(2*i+j))
    assert code.min()>0
    return code
code=memberships(v)
frozen=np.load('sources.npz',allow_pickle=False)
delta=(frozen['initial_xyz'].astype(int)-center+128)%256-128
d2=(delta**2).sum(axis=1)
dm_members=memberships(delta)
dm_shell=(d2>144)&(d2<=576)
budgets={r['endpoint']:r for r in csv.DictReader(open('budget.csv')) if r['model']=='q'}
geom=json.loads(Path('geometry.json').read_text())['shapes']
names=['-x','+x','-y','+y','-z','+z']
out=[]
for mask in range(64):
    keep=(mask&code)!=0
    extra=float(rho[keep].sum())
    if mask in (16,63):
        ref=geom['inclusive_cone_union' if mask==16 else 'sphere24']
        assert ref['parent_cells']==7153+int(keep.sum())
        np.testing.assert_allclose(extra,(ref['initial_gas_mass']-geom['inside']['initial_gas_mass'])*256**3,rtol=1e-12)
    row=dict(mask=mask,sectors=' '.join(s for i,s in enumerate(names) if mask&(1<<i)),
             number=mask.bit_count(),initial_cells=7153+int(keep.sum()),exterior_mass=extra)
    dm=((d2<=144)|(dm_shell&((dm_members&mask)!=0)))
    for i,(name,b) in enumerate((n,budgets[n]) for n in ('q90','l90')):
        g,base=float(b['gas_mean_cell_units']),float(b['from_r12'])
        row[name+'_gas_ceiling']=min(1.,base+extra/g)
        selected=(frozen['membership']&(1<<i))!=0
        row[name+'_cdm_fraction']=dm[selected].mean()
    out.append(row)
with open('sectors.csv','x') as f:
    w=csv.DictWriter(f,fieldnames=out[0],lineterminator='\n')
    w.writeheader()
    w.writerows(out)
summary={}
for count in range(7):
    subset=[r for r in out if r['number']==count]
    summary[count]=dict(configurations=len(subset),min_cells=min(r['initial_cells'] for r in subset),
                        max_cells=max(r['initial_cells'] for r in subset))
    for name in budgets:
        upper=[r[name+'_gas_ceiling'] for r in subset]
        summary[count][name]=dict(largest_gas_ceiling=max(upper),
            feasible_gas_budget=sum(v>=.9 for v in upper),
            also_covers_90pct_cdm=sum(int(r[name+'_gas_ceiling']>=.9 and r[name+'_cdm_fraction']>=.9) for r in subset))
print(json.dumps(summary,indent=2,allow_nan=False))
