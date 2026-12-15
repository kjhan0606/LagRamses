"""Compare L11 and L12 cache registration inside parent-defined regions."""
from pathlib import Path
import json
import sys
import h5py
import numpy as np
from scipy.spatial import cKDTree
from dwarf_trace_all import sphere
from g480_pair import geometry, sample, metrics
from rar_dwarf_rank import write


def membership(base, low, high):
    src = Path('provenance/results')
    meta = json.loads((src/'ngc1744_parent_1758264/products/center_sensitivity.json').read_text())
    centers, = [r['centers'] for r in meta['candidates'] if r['group_id']==480]
    a = base/'analysis'
    ids = np.load(a/'hop_lcdm_z0_1271118/converted/id_by_row.npy').astype(np.int64)
    assert len(ids)==256**3 and ids.min()==1 and ids.max()==len(ids) and np.all(np.bincount(ids)[1:]==1)
    with h5py.File(meta['snapshot']) as h:
        p = h['particles']
        assert np.array_equal(ids,p['identity'][:]) and np.all(p['mass'][:]==1./256**3)
        xyz = np.column_stack([p[f'x_{i}'][:] for i in (1,2,3)]).astype(float)
        attrs = h['header'].attrs
        box = np.asarray(attrs['boxlen_ini']).item()*100/np.asarray(attrs['h0']).item()
    tree = cKDTree(xyz,boxsize=1.)
    trace = np.load(src/'ngc1744_regions_1758353/products/parent_ids.npz')['g480_r5']
    mapping = np.load(a/'dmo_lagrangian_id_1269366/cell_xyz_by_id.npy',mmap_mode='r')
    cells = mapping[trace-1].astype(int)
    assert len(cells)==len(np.unique(cells,axis=0))==2930 and len(centers)==5
    for root in (low,high):
        np.testing.assert_array_equal(np.loadtxt(root/'points.txt'),(cells+.5)/256)
    flags = np.zeros(len(trace),dtype=int)
    inner = np.zeros_like(flags)
    individual = {}
    for c in centers:
        center = np.array(c['center_box'])
        r = c['r200c_mpc']/box
        group = sphere(tree,ids,center,r)
        assert np.isin(group,trace).all() and abs(len(group)-c['n200c_equiv'])<1
        individual[c['center_method']] = np.isin(trace,group)
        flags += individual[c['center_method']]
        inner += np.isin(trace,sphere(tree,ids,center,9.38e-3/box))
    np.savez_compressed('labels.npz',id=trace,xyz=cells,virial_votes=flags,inner_votes=inner)
    return cells,dict(all=np.ones(len(trace),dtype=bool),virial_all=flags==5,
                      virial_split=(flags>0)&(flags<5),outside=flags==0,inner_any=inner>0,**individual)


def run(base):
    low,high = [base/'initial_conditions'/name for name in
                ('dmo_g480_l11_1758457','dmo_g480_l12_1758504')]
    cells,masks = membership(base,low,high)
    a,b = geometry(low),geometry(high)
    assert max(a[1])==11 and max(b[1])==12
    rows = []
    for i in range(8,12):
        x = sample(low,a[1],cells,i)
        y = sample(high,b[1],cells,i)
        control = sample(high,b[1],cells,i,1)
        for name,take in masks.items():
            n = int(take.sum())
            if n<2:
                continue
            v,w = x[take],y[take]
            errors = np.sqrt(np.mean((w-v)**2,axis=(1,2,3)))
            row = dict(level=i,region=name,parent_cells=n,ideal_l11=n*512,ideal_l12=n*4096,
                       **metrics(v,w),offset_x=metrics(v,control[take])['correlation'],
                       block_rms_p95=float(np.percentile(errors,95)),block_rms_max=float(errors.max()))
            rows.append(row)
    write(Path('shared.csv'),rows)
    assert all(r['correlation']>.95 and abs(r['offset_x'])<.1 for r in rows if r['region']=='all')


if __name__=='__main__':
    run(Path(sys.argv[1]))
