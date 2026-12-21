"""Bound the effect of relocating tagged gas and the size of a shared endpoint footprint."""
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.signal import correlate

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates

def read_tag(branch):
    centre = np.array([15,226,88])
    n = 256
    radius = 24
    cube = np.zeros((2*radius+1,)*3)
    covered = np.zeros_like(cube,dtype=bool)
    total = 0.0
    with h5py.File(Path(branch)/'output_00001/data_00001.h5') as snap:
        np.testing.assert_allclose(snap['header'].attrs['aexp'],.10003091600664463,rtol=1e-10)
        grid = snap['amr/level_8']
        assert not grid['son_flag'][:].any()
        tag = snap['hydro/level_8/uold_18']
        assert tag.size==n**3
        for j in range(0,n**3//8,65536):
            xyz = np.column_stack([grid[f'xg_{i}'][j:j+65536] for i in (1,2,3)])
            offset = (2*grid_parent_coordinates(xyz,8)[:,None,:]+CHILD_BITS-centre+n//2)%n-n//2
            offset = offset.reshape(-1,3)
            mass = np.asarray(tag[8*j:8*j+len(offset)],dtype=float)
            assert np.isfinite(mass).all() and mass.min()>=0
            total += mass.sum()
            keep = np.max(abs(offset),axis=1)<=radius
            indices = tuple((offset[keep]+radius).T)
            assert not covered[indices].any()
            cube[indices] = mass[keep]
            covered[indices] = True
    assert covered.all()
    np.testing.assert_allclose(total/n**3,json.loads((Path(branch)/'summary.json').read_text())['final_mass'],rtol=1e-10)
    return cube/total

def at_shift(q,l,shift):
    # Shift l by this vector, without wrapping the cropped arrays.
    a = tuple(slice(max(delta,0),n+min(delta,0)) for n,delta in zip(q.shape,shift))
    b = tuple(slice(max(-delta,0),n-min(max(delta,0),n)) for n,delta in zip(q.shape,shift))
    return np.minimum(q[a],l[b]).sum()

def best_shift(q,l):
    # The pointwise minimum is the integral of the two common superlevel masks.
    # Downward geometric rounding yields a lower sum; bound the rounding loss
    # multiplicatively plus the unresolved first interval.
    factor, floor = 1.12, 1e-11
    corr = np.zeros(tuple(2*s-1 for s in q.shape))
    step,prev = floor,0.
    while step<=min(q.max(),l.max()):
        counts = correlate((q>=step).astype(float),(l>=step).astype(float),method='fft')
        counts = np.rint(counts)
        assert counts.min()>=0
        corr += (step-prev)*counts
        prev,step = step,step*factor
    upper = factor*corr + q.size*floor + 1e-12
    best = 0.
    winner = None
    tested = 0
    for idx in np.argsort(-upper.ravel()):
        loc = np.unravel_index(idx,upper.shape)
        if upper[loc]<best:
            break
        shift = np.array(loc)-np.array(q.shape)+1
        val = at_shift(q,l,shift)
        assert corr[loc]-1e-12 <= val <= upper[loc]
        tested += 1
        if val>best:
            best,winner = val,shift.tolist()
    assert winner is not None
    return dict(overlap=float(best),shift_l_to_q=winner,exact_shifts_checked=tested)

def common_coverage(q,l,tail):
    # A weighted mixture must enclose at least p if both branches do.
    # Any k cells enclose at most the sum of its k largest cell masses.
    fractions = (.5,.9,.99)
    bounds = {p:[0,q.size] for p in fractions}
    q,l = q.ravel(),l.ravel()
    for w in np.linspace(0,1,65):
        mass = w*q+(1-w)*l
        order = np.argsort(-mass,kind='stable')
        sums = np.cumsum(mass[order])
        both = np.minimum(np.cumsum(q[order]),np.cumsum(l[order]))
        for p,(lb,ub) in bounds.items():
            lower = np.searchsorted(sums,p-tail-1e-12)+1
            feasible = np.searchsorted(both,p+1e-12)+1
            bounds[p] = [max(lb,int(lower)),min(ub,int(feasible))]
    assert all(0<lb<=ub<=q.size for lb,ub in bounds.values())
    return bounds

def summarize(q,l):
    tail = max(0.,1-q.sum())+max(0.,1-l.sum())+1e-12
    assert tail<1e-8
    sq,sl = (np.sort(a.ravel())[::-1] for a in (q,l))
    return dict(crop_mass=[q.sum(),l.sum()],tail_allowance=tail,
                actual=np.minimum(q,l).sum(),translation=best_shift(q,l),
                best_any_cell_permutation=np.minimum(sq,sl).sum(),
                cells_per_model={str(p):[int(np.searchsorted(np.cumsum(v),p))+1 for v in (sq,sl)]
                                 for p in (.5,.9,.99)},common_cell_bounds=common_coverage(q,l,tail))

# Check sign convention, pruning and lower/upper volume bounds on a small fixture.
from itertools import combinations, product
a = np.array([4,1,3,2,1,2,1,0.]).reshape(2,2,2)/14
b = np.roll(a,1,axis=0)
fixture = best_shift(a,b)
assert np.isclose(fixture['overlap'],max(at_shift(a,b,s) for s in product(range(-1,2),repeat=3)))
for p,(low,high) in common_coverage(a,b,1e-12).items():
    exact = min(k for k in range(1,9) if any(min(a.ravel()[list(c)].sum(),b.ravel()[list(c)].sum())>=p-1e-14
                for c in combinations(range(8),k)))
    assert low<=exact<=high
q,l = [read_tag(branch) for branch in ('q','l')]
result = summarize(q,l)
ref = json.loads(Path('prior.json').read_text())['final']['overlap']['1']
np.testing.assert_allclose(result['actual'],ref,atol=result['tail_allowance'],rtol=0)
assert result['actual']<=result['translation']['overlap']+1e-12
assert result['translation']['overlap']<=result['best_any_cell_permutation']+1e-12
print(json.dumps(result,allow_nan=False,indent=2))
