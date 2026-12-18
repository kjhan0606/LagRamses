"""Reconstruct the three-ring log acceleration contrast for every imaging trial."""
import csv
import json
from itertools import product
from pathlib import Path
import numpy as np

geometries=['phangs_geometry','hi_geometry','infrared_geometry']
grids=['384_192','512_192','512_256','768_192','768_288']
cases=['measured','all','120','152','184']
keys=list(product(cases,[-.15,0.,.15],[-.11,0.,.11]))
angles=[120,152,184]
x=np.log10(angles)
fraction=(x[1]-x[0])/(x[2]-x[0])
w=np.array([fraction-1,1.,-fraction])
np.testing.assert_allclose(w@x,0,atol=1e-14)
def load(g,grid):
    rows={}
    with open(Path(g)/f'forces_{grid}.csv') as f:
        for r in csv.DictReader(f):
            assert r['geometry']==g and int(r['mesh'])==int(grid.split('_')[0])
            k=(r['case'],float(r['stellar_offset']),float(r['concentration_offset']))
            assert k not in rows
            acc=np.array([[float(r[f'{field}_{a}_ms2']) for a in angles] for field in 'bqh'])
            assert np.isfinite(acc).all() and (acc>0).all() and (acc[2]>acc[0]).all()
            values=np.log10(acc)@w
            row=[*values,values[1]-values[2]]
            np.testing.assert_allclose(row,[float(r[j]) for j in ('baryon','qumond','nfw','gap')],atol=1e-12,rtol=0)
            rows[k]=[*row,float(r['co_msun']),float(r['extra_msun'])]
    assert set(keys)==set(rows)
    data=np.stack([rows[k] for k in keys]).reshape(5,9,6)
    np.testing.assert_allclose(np.ptp(data[:,:,:2],axis=1),0,atol=1e-13)
    np.testing.assert_allclose(data[1,:,5],data[2:,:,5].sum(axis=0),rtol=1e-12)
    return data

def limits(v):
    return [float(v.min()),float(v.max())]

def envelope(v):
    q,h,gap=v[...,1],v[...,2],v[...,3]
    return dict(paired_gap=limits(gap),qumond=limits(q),nfw=limits(h),
                independent_gap=[float(q.min()-h.max()),float(q.max()-h.min())])

def compare(a,b):
    u,v=a[...,3],b[...,3]
    return dict(max_abs_change=np.max(abs(b-a),axis=(0,1)).tolist(),
                paired_gap_changes_sign=int(np.sum((u>0)!=(v>0))),
                change_exceeds_final_gap=int(np.sum(abs(v-u)>=abs(v))))

all_data=[]
report={}
for g in geometries:
    values=np.stack([load(g,name) for name in grids])
    np.testing.assert_allclose(np.ptp(values[...,4:],axis=0),0,rtol=0,atol=1e-4)
    values=values[...,:4]
    all_data.append(values)
    out=report[g]={}
    for grid,v in zip(grids,values):
        out[grid]=dict(**envelope(v),central=v[0,4].tolist(),
                       gas_shift=limits(v[1:,:,3]-v[0,:,3]))
    for name,i,j in [('500_to_375pc',0,1),('375_to_250pc',1,3),('box_at_500pc',0,2),('box_at_375pc',1,4)]:
        out[name]=compare(values[i],values[j])
    out['all_grids']=envelope(values)
    out['min_paired_gap_across_grids']=values[...,3].min(axis=0).tolist()
v=np.stack(all_data)
report['all_geometries_all_grids']=envelope(v)
report['all_geometries_250pc']=envelope(v[:,3])
print(json.dumps(report,allow_nan=False,indent=2))
