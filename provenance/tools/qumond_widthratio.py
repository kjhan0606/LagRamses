"""Decompose common versus differential log changes for matched octant vectors."""
import csv
from itertools import product
import numpy as np
from qumond_timefields import save
data={}
for n in [256,512]:
    with open(f'{n}.csv') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==96 and all(int(r['n'])==n for r in rows)
    for w in [32,16,8,4,2,1]:
        for law in ['Newtonian','QUMOND']:
            subset=[r for r in rows if int(r['width'])==w and r['law']==law]
            assert [int(r['box']) for r in subset]==list(range(8))
            vectors=np.array([[float(r[k]) for k in 'xyz'] for r in subset])
            direction=np.array(list(product([1,-1],repeat=3)))/np.sqrt(3)
            radial=(vectors*direction).sum(1)
            assert np.all(radial>0)
            data[n,w,law]=np.log10(radial)
summary=[]
pairs=[]
for w in [32,16,8,4,2,1]:
    previous=None
    for n in [256,512]:
        b,q=(data[n,w,k] for k in ('Newtonian','QUMOND'))
        b0,q0=(data[n,32,k] for k in ('Newtonian','QUMOND'))
        db=b-b0
        dq=q-q0
        dr=dq-db
        for j in range(8):
            pairs.append(dict(n=n,width=w,box=j,log_b=b[j],log_q=q[j],d_b=db[j],d_q=dq[j],
                              log_ratio=q[j]-b[j],d_ratio=dr[j]))
        r=dict(n=n,width=w,mean_b=db.mean(),mean_q=dq.mean(),mean_ratio=(q-b).mean(),
               mean_change=dr.mean(),max_abs=max(abs(dr)),resolution_shift=None)
        if previous is not None:
            r['resolution_shift']=max(abs(dr-previous))
            print(w,r['mean_b'],r['mean_q'],r['mean_change'],r['max_abs'],r['resolution_shift'])
        previous=dr
        summary.append(r)
save('pairs.csv',pairs)
save('ratios.csv',summary)
