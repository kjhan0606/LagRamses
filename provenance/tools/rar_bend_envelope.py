"""Separate instrument sampling and centre dependence of three-ring log curvature."""
import csv
from pathlib import Path
import sys
import numpy as np

base,out = map(Path,sys.argv[1:])
out.mkdir()
with (base/'rar_bend_centres_1756100/products/rings.csv').open() as f:
    rows = [row for row in csv.DictReader(f) if row['gap']]
assert len(rows)==864
centres = ['origin','stars','gas','total','px','mx','py','my']
records = []
for gal,n in [('DDO133',8),('DDO168',1)]:
    radii = sorted({float(d['r']) for d in rows if d['galaxy']==gal})
    assert len(radii)==n
    for r in radii:
        a = np.full((2,2,3,8),np.nan)
        for d in rows:
            if d['galaxy']!=gal or float(d['r'])!=r:
                continue
            idx = (['natural','robust'].index(d['gas']),[256,512].index(int(d['cells'])),
                   [64,256,512].index(int(d['rays'])),centres.index(d['centre']))
            assert np.isnan(a[idx])
            a[idx] = float(d['gap'])
        assert np.isfinite(a).all()
        for group,indices in [('origin',[0]),('stars_and_origin',[0,1]),
                              ('axial_and_origin',[0,4,5,6,7]),('all',range(8))]:
            b = a[:,:,:,list(indices)]
            fine = b[:,1,2,:]
            records.append(dict(galaxy=gal,r=r,group=group,minimum=b.min(),maximum=b.max(),
                                sign=int(b.min()>0)-int(b.max()<0),
                                fine_min=fine.min(),fine_max=fine.max(),
                                mesh_max=np.max(abs(b[:,1,2]-b[:,0,2])),
                                rays_max=np.max(abs(b[:,:,2]-b[:,:,1])),
                                offset_max=np.max(abs(fine-fine[:,0:1])),
                                map_max=np.max(abs(fine[0]-fine[1]))))
with (out/'envelope.csv').open('x') as f:
    writer = csv.DictWriter(f,fieldnames=records[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(records)
