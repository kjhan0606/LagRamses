"""Localize the first negative internal energy using completed phase-zero ledgers."""
import csv
import sys
from pathlib import Path
import numpy as np

root=Path(sys.argv[1])
mesh=np.loadtxt(root/'composite_epoch_00014_leaf.tsv')
mesh=mesh[np.argsort(mesh[:,0])]
assert mesh.shape==(31704,13) and len(set(mesh[:,0]))==len(mesh)
assert (mesh[:,1]==8).sum()==8000
summary=[]
bad=[]
for j in range(8):
    a=np.loadtxt(root/f'gravity_kicks_{j:05d}.tsv')
    assert a.shape[1]==17 and np.isfinite(a).all()
    a=a[a[:,0]==0]
    a=a[np.argsort(a[:,1])]
    np.testing.assert_array_equal(a[:,1:3],mesh[:,:2])
    assert (a[:,3:5]>1e-10).all() and (a[:,5]==.025).all()
    np.testing.assert_allclose(a[:,13:16]-a[:,9:12],a[:,3,None]*a[:,5,None]*a[:,6:9],
                               rtol=1e-11,atol=1e-15)
    def energy(k):
        return a[:,k+3]-(a[:,k:k+3]**2).sum(1)/2/a[:,4]
    before,after=energy(9),energy(13)
    change=abs(after-before)
    np.testing.assert_allclose(before,after,rtol=0,atol=1e-15)
    np.testing.assert_array_equal(before<=0,after<=0)
    mask=before<=0
    assert mask.sum()==(43 if j==7 else 0)
    assert np.all(a[mask,2]==8)
    summary.append(dict(step=j+1,count=len(a),nonpositive=int(mask.sum()),min_before=before.min(),
                        min_after=after.min(),max_change=change.max()))
    for i in np.flatnonzero(mask):
        x=mesh[i,2:5]
        edge=int(np.floor(np.minimum(x-63/128,73/128-x).min()*256))
        assert 0<=edge<10
        bad.append(dict(cell=int(a[i,1]),x=x[0],y=x[1],z=x[2],edge_layer=edge,
                        rho_in=a[i,3],rho_out=a[i,4],before=before[i],after=after[i]))
np.testing.assert_allclose(after.min(),-1.506e-6,atol=5.1e-10,rtol=0)
for name,rows in [('energy.csv',summary),('affected.csv',bad)]:
    with open(name,'x') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
print('step8',summary[-1])
print('edge layers',np.bincount([r['edge_layer'] for r in bad],minlength=10))
print('maximum internal energy change',max(r['max_change'] for r in summary))
