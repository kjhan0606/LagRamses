"""Measure heavy particle proximity at step two on the periodic mass lattice."""
from pathlib import Path
import sys
import numpy as np
from scipy.spatial import cKDTree
from rar_dwarf_rank import write


def distance(x,c):
    d = x-c
    d -= np.rint(d)
    return np.linalg.norm(d,axis=1)*2048


def main(pair,sites,terminal=None):
    key = np.fromfile(sites/'G480_SITE_KEYS.bin',dtype='<i4')
    n = 2930*512
    assert len(key)==30465513 and key.min()==0
    np.testing.assert_array_equal(np.sort(key[key>0]),np.arange(1,n+1))
    with np.load(sites/'labels.npz') as f:
        np.testing.assert_array_equal((f['xyz']+[-1,26,-37])%256,np.loadtxt(pair/'target.xyz'))
        masks = dict(inner_any=f['inner_votes']>0,virial_all=f['virial_votes']==5,
                     traced=np.ones(2930,dtype=bool))
    tagged = np.empty((n,3))
    pos = np.empty((len(key),3))
    level = np.zeros(len(key),dtype=np.int8)
    counts = np.zeros((10,5),dtype=np.int64)
    for r in range(1,9):
        if terminal is None:
            raw = np.fromfile(pair/f'G480_ID_TRACE_{r:03}.bin',dtype='<f8').reshape(-1,9)
        else:
            packed = np.fromfile(pair/f'G480_POSITION_{r:03}.bin',dtype='<f8').reshape(-1,5)
            assert np.isfinite(packed).all()
            tag = packed[:,1].astype(int)
            np.testing.assert_array_equal(tag,packed[:,1])
            mass,mesh = divmod(tag,100)
            assert mass.min()>=8 and mass.max()<=11 and mesh.min()>=8 and mesh.max()<=17
            counts += np.bincount(5*(mesh-8)+mass-8,minlength=50).reshape(10,5)
            raw = np.column_stack([packed[:,0],mass,mesh,packed[:,2:]])
        ids = raw[:,0].astype(int)-1
        assert np.array_equal(ids+1,raw[:,0]) and ids.min()>=0 and ids.max()<len(key)
        assert len(np.unique(ids))==len(ids) and not level[ids].any()
        level[ids] = raw[:,1]
        np.testing.assert_array_equal(level[ids],raw[:,1])
        pos[ids] = raw[:,3:6]%1
    if terminal is not None:
        np.testing.assert_array_equal(counts,terminal)
    np.testing.assert_array_equal(np.bincount(level),[0]*8+[16717862,194111,630372,12923168])
    assert (level[key>0]==11).all() and np.isfinite(pos).all()
    tagged[key[key>0]-1] = pos[key>0]
    assert np.all(np.ptp(tagged,axis=0)<.5)
    heavy = level<11
    tree = cKDTree(pos[heavy],boxsize=1.)
    near,idx = tree.query(tagged)
    near *= 2048
    np.testing.assert_allclose(near,distance(tagged,tree.data[idx]))
    for i in (0,n//2,n-1):
        np.testing.assert_allclose(near[i],distance(tree.data,tagged[i]).min())
    rows = []
    for name,mask in masks.items():
        sel = mask.repeat(512)
        points = tagged[sel]
        center = points.mean(axis=0)
        radii = distance(points,center)
        d = distance(pos,center)
        first = d[heavy].min()
        q = near[sel]
        for pct in (50,90,99,100):
            radius = np.percentile(radii,pct)
            bins = np.bincount(level[d<=radius],minlength=12)[8:]
            coarse = bins[:3]@[512,64,8]
            assert (coarse>0)==(radius>=first)
            rows.append(dict(region=name,n=len(q),min_gap=q.min(),p01_gap=np.percentile(q,1),
                             median_gap=np.median(q),within8=int((q<=8).sum()),
                             first_heavy=first,percentile=pct,radius=radius,
                             n8=bins[0],n9=bins[1],n10=bins[2],n11=bins[3],
                             heavy_fraction=coarse/(coarse+bins[3])))
    write(Path('buffer.csv'),rows)


if __name__=='__main__':
    np.testing.assert_allclose(distance(np.array([[.99,0,0]]),[.01,0,0]),.02*2048)
    main(*map(Path,sys.argv[1:]))
