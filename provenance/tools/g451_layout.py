"""Replay production and candidate G451 domains without writing restart files."""
from itertools import product
import json
from pathlib import Path

import h5py
import numpy as np

from g451_repack import (BASE, LEVELS, SHIFT, balanced_cuts, base_lookup, check_schema, layout, old_cuts,
                         owner, particles)

N = 1 << BASE


def returns(f, lookup, nr):
    # Each refined base cell covers all eight child octants. Its leaves use
    # all 27 nearby base values under the actual trilinear prolongation.
    # A domain boundary is always between base cells in these QUMOND cases.
    refined = f['amr/level_9']
    coords = np.stack([refined[f'xg_{i}'][:] for i in (1,2,3)])
    origin = np.floor(N*coords).astype(np.int32)
    assert np.all(coords*N == origin+0.5)
    assert origin.shape[1] == np.count_nonzero(f['amr/level_8/son_flag'][:])
    assert np.unique(np.ravel_multi_index(tuple(origin), (N,)*3)).size == origin.shape[1]
    domain = lookup[tuple(origin)].astype(np.int64)-1
    needed = []
    for offset in product((-1,0,1), repeat=3):
        nb = (origin+np.array(offset)[:,None])%N
        foreign = lookup[tuple(nb)] != domain+1
        keys = np.ravel_multi_index(tuple(nb[:,foreign]), (N,)*3, order='F')
        needed.append(domain[foreign]*(N**3) + keys)
    extra = np.unique(np.concatenate(needed))
    count = np.bincount(lookup.ravel(),minlength=nr+1)[1:]
    count += np.bincount(extra//(N**3),minlength=nr)
    assert len(count)==nr and count.sum()==N**3+len(extra) and min(count)>0
    return dict(requested=int(count.sum()), min_per_rank=int(count.min()), max_per_rank=int(count.max()),
                fraction_of_full_return=float(count.sum()/(nr*N**3)), remote_stencil_cells=len(extra),
                minimum_empty_fft_slabs=max(0,nr-N))


def audit(model):
    old, step, previous, pack = {'l': (8,572,32,1895712), 'q': (16,480,64,1895711)}[model]
    known = json.loads(Path(f'{pack}.json').read_text())
    with h5py.File(f'{model}.h5','r') as f:
        check_schema(f,model,old,step)
        tree, recorded, saved = layout(f,old,previous)
        np.testing.assert_array_equal(recorded,known['cuts_base'])
        np.testing.assert_array_equal(saved,known['old_octs'])
        cdf = np.zeros(N**3,dtype=np.int64)
        for level in LEVELS:
            np.add.at(cdf,tree[level],1)
        np.cumsum(cdf,out=cdf)
        assert cdf[-1] == saved.sum()
        result = {}
        if model=='q':
            cuts = old_cuts(f,old)
            assert np.all(cuts % (1<<SHIFT) == 0)
            lookup = base_lookup(cuts >> SHIFT)
            result[str(old)] = dict(fft=returns(f,lookup,old), layout='saved')
        for nr in (previous,128,256,512):
            cuts = balanced_cuts(cdf,nr)
            lookup = base_lookup(cuts)
            sizes = np.bincount(lookup.ravel(),minlength=nr+1)
            assert sizes[0]==0
            np.testing.assert_array_equal(sizes[1:],np.diff(np.r_[0,cuts,N**3]))
            gridmax = ((40000000//nr+63)//64)*64
            partmax = (256000000 if model=='l' else 4194304)//nr
            by_level = []
            for level in LEVELS:
                mesh = f[f'amr/level_{level}']
                assert np.iinfo(mesh['cpu_map'].dtype).max >= nr
                ids = owner(lookup,[mesh[f'xg_{k}'][:] for k in (1,2,3)])
                np.testing.assert_array_equal(ids,np.searchsorted(cuts,tree[level],side='right')+1)
                count = np.bincount(ids,minlength=nr+1)[1:]
                assert len(count)==nr and count.sum()==len(tree[level])
                by_level.append(count)
                if nr==previous:
                    np.testing.assert_array_equal(count,known['by_level'][str(level)])
            by_level = np.array(by_level)
            grids = by_level.sum(axis=0)
            p = particles(f['particles'],lookup)
            count = np.bincount(p,minlength=nr+1)
            assert len(count)==nr+1 and not count[0] and count.sum()==len(p)
            if model=='l':
                assert np.all(count[1:] > 0)
            if nr==previous:
                np.testing.assert_array_equal(grids,known['new_octs'])
                np.testing.assert_array_equal(count[1:],known['new_particles'])
            active = by_level[BASE-1:]
            rec = dict(layout='balanced',octs=int(grids.sum()),max_octs=int(grids.max()),grid_capacity=gridmax,
                       particles=len(p),max_particles=int(count.max()),particle_capacity=partmax,
                       twice_owned_fits=bool(2*grids.max()<gridmax and 2*count.max()<partmax),
                       oct_peak_over_mean=float(grids.max()/grids.mean()),
                       level_cost_ratio=float(active.max(axis=1).sum()/active.mean(axis=1).sum()),
                       levels_without_work=(active==0).sum(axis=1).tolist())
            if model=='q':
                rec['fft'] = returns(f,lookup,nr)
            result[str(nr)] = rec
            print(model,nr,rec,flush=True)
    return result


result = {m:audit(m) for m in ('q','l')}
Path('capacities.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
