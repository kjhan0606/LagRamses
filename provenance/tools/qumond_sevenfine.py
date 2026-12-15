"""Refine the uniform force reference with the L7 mass field held fixed."""
import csv
from itertools import product
from pathlib import Path
import sys
import numpy as np
from qumond_liveparts import norm,close,save,owner,uniform


def direct(rows,c,a0,n):
    ids=owner(rows,128)
    rho=rows[ids,6]
    for axis in range(3):
        rho=rho.repeat(n//128,axis=axis)
    field=uniform(rho,c,a0)[1]
    def means(idx):
        step=n//32
        origin=n//2
        sl=tuple(slice(origin+i*step,origin+(i+1)*step) for i in idx)
        return [-a[sl].mean() for a in field]
    return np.array([means(idx) for idx in product(range(2),repeat=3)])


with open('prior.csv') as f:
    prior=[r for r in csv.DictReader(f) if r['mesh']=='original']
with open('coarse.csv') as f:
    coarse=list(csv.DictReader(f))


def sample(table,k,n):
    a=[row for row in table if int(row['n'])==n and int(row['epoch'])==j and row['box'].isdigit()]
    assert [int(row['box']) for row in a]==list(range(8))
    return np.array([[float(row[k+i]) for i in 'xyz'] for row in a])


summary=[]
vectors=[]
for j in (0,6,16):
    with (Path(sys.argv[3])/'l7/seed'/f'composite_epoch_{j:05d}_leaf.tsv').open() as f:
        c,a0,*ext=map(float,next(f).split()[2:])
        assert not any(ext)
        rows=np.loadtxt(f)
    scale=norm(sample(prior,'direct',256))
    compiled=sample(coarse,'compiled',256)
    low=sample(coarse,'direct',128)
    mid=sample(coarse,'direct',256)
    close(direct(rows,c,a0,256),mid,atol=1e-16,rtol=1e-12)
    high=direct(rows,c,a0,512)
    assert np.isfinite(high).all()
    err=compiled-high
    item=dict(epoch=j,error256=norm(compiled-mid)/scale,error512=norm(err)/scale,
              change256=norm(mid-low)/scale,change512=norm(high-mid)/scale,
              bulk512=np.sqrt(8)*norm(err.mean(0))/scale,
              differential512=norm(err-err.mean(0))/scale)
    summary.append(item)
    for i,x in enumerate(high):
        vectors.append(dict(epoch=j,box=i,x=x[0],y=x[1],z=x[2]))
    print(item,flush=True)
save('rms.csv',summary)
save('vectors.csv',vectors)
