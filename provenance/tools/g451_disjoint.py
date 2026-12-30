"""Check the conditional signs by direct sums and thin overlapping translations."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_translation import (N, SHAPE, ZERO, Footprint, initial, padded_extent, read)
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from lcdm_g434_trace_density import grid


def select_shifts(seed, hist, mask, ref):
    bounds = padded_extent(seed,'q')
    np.testing.assert_array_equal(bounds,ref['excluded_box_half_open'])
    pad = np.zeros(SHAPE,dtype=bool)
    pad[tuple(slice(i,j) for i,j in bounds.T)] = True
    valid = mask.outside(pad)
    assert valid.sum() == ref['outside'] and not valid[ZERO]
    w = ref['primary_width_sigma']
    assert w == .05
    # Order depends entirely on the initial state. Break ties by grid index.
    cuts = {'density':[], 'density_flux':[], 'reflected':[]}
    checks = {}
    for m in 'lq':
        _, d, r = initial(seed,m,mask,hist,valid,checks)
        for name in ref['initial'][m]:
            np.testing.assert_allclose(checks[m][name],ref['initial'][m][name],rtol=1.e-10,atol=1.e-14)
        cuts['density'].append(d-d[ZERO])
        cuts['density_flux'].extend([cuts['density'][-1],r-r[ZERO]])
        cuts['reflected'].append(d+d[ZERO])
    result = {}
    for name, axes in cuts.items():
        use = valid.copy()
        for axis in axes:
            use &= abs(axis) <= w
        cells = np.argwhere(use)
        assert len(cells) == ref['comparisons']['extend']['pairs'][str(w)][name]['count']
        score = sum(axis[use]**2 for axis in axes)
        order = np.argsort(score,kind='stable')
        result[name] = cells[order],np.sqrt(score[order])
    return result


def output(path, model, hist, cells):
    """Read AMR leaves in file order into z,y,x arrays, without any FFT."""
    summary = read(path.parents[1]/'summary.json')
    assert summary['model']==model and not summary['cumulative_births'] and not summary['sinks']
    assert path.stat().st_size==summary['checkpoint_bytes']
    mass = np.zeros(N**3)
    volume = np.zeros(N**3)
    refined = np.zeros(N**3,dtype=bool)
    total = 0
    with h5py.File(path, 'r') as f:
        header = f['header'].attrs
        assert header['nstep_coarse'].item()==summary['step']==(572 if model=='l' else 480)
        factor = header['omega_m'].item()/header['omega_b'].item()
        for lvl in range(8,21):
            name = f'level_{lvl}'
            if name not in f['amr']:
                continue
            mesh = f['amr'][name]
            dv = 8.**(8-lvl)
            for i in range(0,len(mesh['xg_1']),65536):
                sl = slice(i,i+65536)
                child = slice(8*i,8*(i+65536))
                flags = mesh['son_flag'][child].reshape(-1,8)
                assert np.all((flags==0)|(flags==1))
                oct_id,slot = np.where(flags==0)
                if not len(slot):
                    continue
                xyz = np.stack([mesh[f'xg_{d}'][sl] for d in (1,2,3)],axis=-1)
                parent = grid_parent_coordinates(xyz,lvl)
                xyz = (2*parent[oct_id]+CHILD_BITS[slot])//(2**(lvl-8))
                # One contribution per occupied base cell in this chunk.
                idx, rev, count = np.unique(xyz @ [1,N,N*N],return_inverse=True,return_counts=True)
                rho = f['hydro'][name]['uold_1'][child].reshape(-1,8)[oct_id,slot]
                assert rho.min()>0 and np.isfinite(rho).all()
                mass[idx] += dv*np.bincount(rev.ravel(),weights=rho)
                volume[idx] += dv*count
                if lvl>8:
                    refined[idx] = True
                total += len(rho)
    assert (volume==1.).all() and total==summary['leaves']
    np.testing.assert_allclose(mass.mean(),summary['gas_mass_box'],rtol=1.e-11,atol=0.)
    mass *= factor
    np.testing.assert_allclose(mass[cells @ [1,N,N*N]],hist[model+'_extend'],rtol=1.e-11,atol=0.)
    return mass,refined


def thin(key, occupied):
    """Greedily accept in the given order only if no base cell is shared."""
    keep = np.zeros(len(key),dtype=bool)
    for i,row in enumerate(key):
        if not occupied[row].any():
            occupied[row] = True
            keep[i] = True
    return keep


def changes(growth, subset):
    u,v = growth[subset].T
    row = dict(count=len(u),first_gains_second_loses=int(((u>0)&(v<0)).sum()),
               second_gains_first_loses=int(((v>0)&(u<0)).sum()),
               both_gain=int(((u>0)&(v>0)).sum()),both_lose=int(((u<0)&(v<0)).sum()),
               first_greater=int((u>v).sum()))
    if len(u):
        row.update(l_quantiles=np.quantile(u,[.1,.5,.9]).tolist(),
                   q_quantiles=np.quantile(v,[.1,.5,.9]).tolist())
    return row


def compare(label, locations, score, cells, start, end, ref, writer):
    keep = np.zeros(len(locations),dtype=bool)
    coarse = np.ones(len(locations),dtype=bool)
    occupied = np.zeros(N**3,dtype=bool)
    union = np.zeros_like(occupied)
    growth = np.empty((len(locations),2))
    for i in range(0,len(keep),128):
        sl = slice(i,i+128)
        xyz = (locations[sl,None,:]+cells)%N
        key = xyz @ [1,N,N*N]
        union[key] = True
        keep[sl] = thin(key,occupied)
        for j,m in enumerate('lq'):
            mass,refined = end[m]
            coarse[sl] &= ~refined[key].any(axis=1)
            growth[sl,j] = mass[key].sum(axis=1)/start[m][key].sum(axis=1)-1.
    assert keep.any() and occupied.sum()==keep.sum()*len(cells)
    assert np.isfinite(growth).all()
    orig = ref['comparisons']['extend']['pairs']['0.05'][label]
    all_counts = changes(growth,slice(None))
    assert all(all_counts[k]==v for k,v in orig.items())
    for i in np.flatnonzero(keep):
        writer.writerow([label,*locations[i],score[i],int(coarse[i]),*growth[i]])
    return dict(union_cells=int(union.sum()), disjoint_upper_bound=int(union.sum()//len(cells)),
                all=all_counts, disjoint=changes(growth,keep), coarse_end=changes(growth,coarse),
                disjoint_coarse_end=changes(growth,keep&coarse))


def main(seed):
    occ = np.zeros(24,dtype=bool)
    first = thin(np.array([[1,4],[2,4],[7,8]]),occ)
    second = thin(np.array([[7,4],[2,3]]),occ)
    assert first.tolist()==[True,False,True] and second.tolist()==[False,True]
    ref = read('selection.json')
    assert ref['mode']=='history'
    hist = np.genfromtxt('parent_cells.csv.gz',delimiter=',',names=True)
    cells = np.column_stack([hist['i'+d] for d in 'xyz']).astype(int)
    assert len(cells)==2015
    selected = select_shifts(seed,hist,Footprint(cells,SHAPE),ref)
    start,end = {},{}
    stage,l,q = Path('snapshots.txt').read_text().splitlines()[-1].split()
    assert stage=='extend'
    for model,path in zip('lq',[l,q]):
        assert path==ref['comparisons'][stage]['fields'][model]['snapshot']
        raw,off = grid(seed/model/'ics/level_008/ic_deltab',99,8,omega_m=.315 if model=='l' else .0493017)
        assert raw.shape==SHAPE and not off.any()
        start[model] = 1.+raw.ravel().astype(float)
        end[model] = output(Path(path),model,hist,cells)
        print(model,'verified',flush=True)
    with open('disjoint.csv','x',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(['match','sx','sy','sz','distance_sigma','all_coarse_end','growth_l','growth_q'])
        results = {label:compare(label,loc,score,cells,start,end,ref,writer)
                   for label,(loc,score) in selected.items()}
    Path('disjoint.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]))
