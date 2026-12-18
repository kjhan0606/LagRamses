"""Compare where gas is dense relative to its surroundings on a common mesh."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from g434_matched_density import snapshot_density, N
from g434_matched_thermal import refmap

q,hq=refmap(Path('qmask'))
l,hl=refmap(Path('lmask'))
np.testing.assert_array_equal(q,l)
np.testing.assert_allclose(hq,hl,rtol=2e-6,atol=0)
xyz=np.argwhere(q)
assert len(xyz)==15116
ix=tuple(xyz.T)
epochs=(.011511148041794756,.015019007540725183)
fields={}
rows=[]
control=Path('reference.npz').exists()
if control:
    ref=np.load('reference.npz',allow_pickle=False)
    np.testing.assert_array_equal(ref['xyz'],xyz)
    for m in 'QL':
        for j in (0,1):
            for s in (0,1,2,4):
                fields[m+str(j),s]=ref[f'{m}{j}_{s}']
    assert len(sys.argv)==3
    runs=[('N',None,sys.argv[1:])]
else:
    assert len(sys.argv)==5
    runs=[('Q','QUMOND',sys.argv[1:3]),('L','LCDM',sys.argv[3:5])]
for model,arm,paths in runs:
    for j,path in enumerate(paths):
        a,meta=snapshot_density(path)
        np.testing.assert_allclose([meta['aexp'],meta['boxlen_ini'],meta['h0']],[epochs[j],25,67.36],rtol=1e-7,atol=0)
        np.testing.assert_allclose(meta['aexp'],epochs[j],rtol=1e-10,atol=0)
        assert (meta['omega_m']>2*meta['omega_b'])==(model=='L')
        if control:
            np.testing.assert_allclose(meta['omega_m'],meta['omega_b'],rtol=1e-6,atol=0)
            assert np.isfinite(a).all() and a.min()>-1
        else:
            archive=json.loads(Path(f'thermal{j}.json').read_text())[arm]
            direct=archive['regions']['initial_zoom_mask']['gas_mass_code']
            np.testing.assert_allclose((1+a[ix]).sum()*meta['gas_mass_code']/N**3,direct,rtol=1e-10,atol=0)
        fields[model+str(j),0]=a[ix]
        for s in (1,2,4):
            smooth=gaussian_filter(a,sigma=s,mode='wrap')
            assert abs(smooth.mean()-a.mean())<1e-13
            # Verify the periodic separable kernel at three masked positions.
            t=np.arange(-4*s,4*s+1)
            w=np.exp(-.5*(t/s)**2)
            w/=w.sum()
            for p in xyz[[0,len(xyz)//2,-1]]:
                sub=a[np.ix_(*((p[:,None]+t)%N))]
                np.testing.assert_allclose(smooth[tuple(p)],np.einsum('i,j,k,ijk',w,w,w,sub),atol=1e-14)
            fields[model+str(j),s]=a[ix]-smooth[ix]
        del a,smooth

def top(v,k):
    order=np.argsort(-v)
    assert v[order[k-1]]>v[order[k]]
    return order[:k]

def nearest(i,j):
    return cKDTree(xyz[j],boxsize=N).query(xyz[i])[0]

for s in (0,1,2,4):
    for model in ('QLN' if control else 'QL'):
        fields[model+'d',s]=fields[model+'1',s]-fields[model+'0',s]
    pairs=[('Q0','L0'),('Q1','L1'),('Q0','Q1'),('L0','L1'),('Qd','Ld')]
    if control:
        pairs.extend([('N0','N1')]+[(m+j,'N'+j) for m in 'QL' for j in '01d'])
    for x,y in pairs:
        u,v=fields[x,s],fields[y,s]
        assert np.isfinite([u,v]).all()
        for k in (152,756,1512):
            i,j=top(u,k),top(v,k)
            d,e=nearest(i,j),nearest(j,i)
            same=len(np.intersect1d(i,j))
            assert same==(d==0).sum()==(e==0).sum()
            rows.append(dict(first=x,second=y,sigma=s,count=k,common=same,
                within_one_xy=int((d<=1).sum()),within_one_yx=int((e<=1).sum()),
                median_xy=np.median(d),median_yx=np.median(e),
                r=np.corrcoef(u,v)[0,1],scatter_x=u.std(),scatter_y=v.std(),
                positive_x=int((u>0).sum()),positive_y=int((v>0).sum())))
with open('overlap.csv','x') as f:
    out=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
np.savez_compressed('fields.npz',xyz=xyz,**{f'{key}_{s}':val for (key,s),val in fields.items()})
