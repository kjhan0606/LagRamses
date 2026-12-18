"""Compare independent choices of translating frame across fixed CO and grid tests."""
import csv
import json
from pathlib import Path
from itertools import product
import numpy as np

with open('frames.csv') as f:
    rows=list(csv.DictReader(f))
geoms=sorted({(r['origin'],r['geometry']) for r in rows})
assert len(geoms)==4
models=('newton','qumond')
frames=('raw','origin','total','stellar','gas')
cases=[(256,1.),(512,1.),(512,.5),(512,2.),(512,0.)]
values={}
for r in rows:
    k=(r['origin'],r['geometry'],r['model'],r['frame'],int(r['mesh']),float(r['co_factor']),int(r['pair']))
    assert k not in values
    values[k]=np.array([float(r[name]) for name in ('ax','ay','outward','match_003','match_005')])
assert len(values)==4*2*5*5*9
out=[]
for geom,model,frame in product(geoms,models,frames):
    a=np.array([[values[(*geom,model,frame,*case,j)] for j in range(1,10)] for case in cases])
    assert np.isfinite(a).all() and np.all(a[:,:,:2]==a[:,:1,:2])
    assert np.all(a[:,:,3]<=a[:,:,4]) and not np.any((a[:,:,2]>0)&(a[:,:,4]>0))
    vec=a[:,0,:2]*1e12
    norm=lambda x:np.linalg.norm(x,axis=-1)
    out.append(dict(origin=geom[0],geometry=geom[1],model=model,frame=frame,
                    magnitude_512=norm(vec[1]),grid_change=norm(vec[1]-vec[0]),
                    co_change=max(norm(vec[2:4]-vec[1])),outward=int(a[:4,:,2].sum()),
                    nominal003=int(a[1,:,3].sum()),nominal005=int(a[1,:,4].sum()),
                    all003=int(a[:4,:,3].all(0).sum()),all005=int(a[:4,:,4].all(0).sum()),
                    withzero005=int(a[:,:,4].all(0).sum())))
with open('comparison.tsv','x') as f:
    writer=csv.DictWriter(f,fieldnames=out[0].keys(),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(out)
report={}
for model,frame in product(models,frames):
    group=[r for r in out if r['model']==model and r['frame']==frame]
    report[model+'_'+frame]={k:[min(r[k] for r in group),max(r[k] for r in group)] for k in list(out[0])[4:]}
Path('summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
