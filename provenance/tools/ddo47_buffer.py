"""Group 1059 full-cell enclosures for alternative centres and radial cuts."""
import json
from pathlib import Path
from itertools import product
import sys
import h5py
import numpy as np
from scipy.spatial import ConvexHull
from lcdm_z0_candidate_lagrangian_trace import tag_catalog
from ngc2403_external_halo import write_table


def corners(cells, pad):
    offsets = np.array(list(product((-1,1),repeat=3)))
    return ((cells[:,None,:]+.5+offsets*(.5+pad/16))/256).reshape(-1,3)


def enclose(cells, pad):
    pts = corners(cells,pad)
    hull = pts[ConvexHull(pts).vertices]
    q = np.column_stack((hull,np.ones(len(hull))))
    weights = np.ones(len(q))/len(q)
    for _ in range(5000):
        score = np.sum((q @ np.linalg.inv((q.T*weights)@q))*q,axis=1)
        j = score.argmax()
        s = score[j]
        if s<=4.004:
            break
        step = (s-4)/(4*(s-1))
        weights *= 1-step
        weights[j] += step
    center = weights@hull
    x = hull-center
    matrix = np.linalg.inv((x.T*weights)@x)/3
    delta = pts-center
    matrix /= np.max(np.sum((delta@matrix)*delta,axis=1))*1.00001
    assert np.linalg.eigvalsh(matrix).min()>0
    return center%1,matrix


def covered(cells, pad, center, matrix):
    d = corners(cells,pad)-center
    d -= np.rint(d)
    return np.max(np.sum((d@matrix)*d,axis=1).reshape(-1,8),axis=1)<=1


snap,tags,mapping,src,out = map(Path,sys.argv[1:])
gid = 1059
groups = json.loads((src/'center_sensitivity.json').read_text())['candidates']
profiles, = [g['centers'] for g in groups if g['group_id']==gid]
assert len(profiles)==5 and min(p['n200c_equiv'] for p in profiles)>=500
with h5py.File(snap) as f:
    header = f['header'].attrs
    box = float(np.asarray(header['boxlen_ini']).item())*100/float(np.asarray(header['h0']).item())
    assert abs(box-25/.6736)<1e-4
    p = f['particles']
    ids = p['identity'][:].astype(np.int64)
    xyz = np.column_stack([p[f'x_{i}'][:] for i in (1,2,3)]).astype(float)
assert len(ids)==256**3 and np.all(np.bincount(ids)[1:]==1) and ids.min()==1
members = ids[tag_catalog(tags,len(ids))[0]==gid]
lattice = np.load(mapping,mmap_mode='r')
dist = []
for profile in profiles:
    d = xyz-np.array(profile['center_box'])
    d -= np.rint(d)
    dist.append(np.sqrt(np.einsum('ij,ij->i',d,d))*box/profile['r200c_mpc'])
    del d
nearest = np.minimum.reduce(dist)
original = np.union1d(members,ids[dist[0]<=3])
with np.load(src/'candidate_traces.npz') as archive:
    np.testing.assert_array_equal(original,archive['g1059_r3_ids'])
    np.testing.assert_array_equal(lattice[original-1],archive['g1059_r3_cell_xyz'])
sets = {k:np.union1d(members,ids[nearest<=k]) for k in (3,4,5)}
sets[0] = original
cells = {k:lattice[v-1].astype(int) for k,v in sets.items()}
anchor = cells[0][0]
rows = []
for k in (0,3,4,5):
    a = cells[k]
    unwrapped = (a-anchor+128)%256-128+anchor
    assert np.max(np.ptp(unwrapped,axis=0))<128
    np.savetxt(out/f'points_{k}.txt',(a+.5)/256,fmt='%.12f')
    for pad in (0,4,8):
        center,matrix = enclose(unwrapped,pad)
        assert covered(a,pad,center,matrix).all()
        extent = np.sqrt(np.diag(np.linalg.inv(matrix)))
        assert max(extent)<.5
        def line(key,v):
            return key+' = '+', '.join(format(t,'.16g') for t in v)+'\n'
        with (out/f'region_{k}_{pad}.ini').open('x') as f:
            f.write('[setup]\nregion = ellipsoid\n'+line('region_ellipsoid_center',center))
            for i in range(3):
                f.write(line(f'region_ellipsoid_matrix[{i}]',matrix[i]))
        missing = {f'miss_{j}':int(sum(~covered(cells[j],0,center,matrix))) for j in (3,4,5)}
        vol = 4*np.pi/3/np.sqrt(np.linalg.det(matrix))
        rows.append(dict(case=k,pad=pad,blocks=len(a),extra=len(a)-len(original),
                         **missing,volume_fraction=vol,approx_l12=round(vol*4096**3),
                         bbox_l12=round(np.prod(2*extent*4096))))
write_table(out/'summary.csv',rows)
