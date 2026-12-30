"""Trace a change of particle list visits back to IDs, levels and phase space."""
import json
from pathlib import Path
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records

N = 51_043_042
DT = np.dtype([('id', '<u4'), ('mask', '<u2'), ('level','<u2'), ('state','<f8',(7,))])
PHASES = ('before_agn','after_cooling')
BITS = np.array([i.bit_count() for i in range(32)])
BLOCK = 262144


def census(log, phase):
    text = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',log)
    values = records(text,'RAR_GLOBAL_INVENTORY_V1'+phase,33)
    row, = values[values[:,0] == 572]
    assert np.isfinite(row).all() and row[2] == 18 and row[22] == N
    assert not row[24:29].any() and not row[30:].any()
    return row


def load(ranks, phase):
    root = Path(str(ranks))
    file = 'reference.txt' if ranks == 8 else 'history32.log'
    row = census((root/'rank_0.log').read_text(), phase)
    old = census((root/file).read_text(), phase)
    np.testing.assert_array_equal(row[[21,22,29]],old[[21,22,29]])
    np.testing.assert_allclose(row,old,rtol=1e-7,atol=1e-25)
    table = np.zeros(N+1,dtype=DT)
    tally = np.zeros((5,4),dtype=np.int64)
    count = 0
    free = 0
    for rank in range(1,ranks+1):
        log = (root/f'rank_{rank-1}.log').read_text()
        lines = [list(map(int, line.split()[2:])) for line in log.splitlines()
                 if line.strip().startswith('G451_VISIT_V1 '+phase+' ')]
        stats = np.array(lines,dtype=np.int64)
        assert stats.shape == (5,7) and np.all(stats[:,0] == rank)
        assert np.all(stats[:,6] == stats[0,6])
        np.testing.assert_array_equal(stats[:,1],np.arange(8,13))
        tally += stats[:,2:6]
        free += int(stats[0,6])
        path = root/f'visits_{phase}_{rank:05d}.bin'
        nr, spare = divmod(path.stat().st_size, DT.itemsize)
        assert spare == 0 and nr == (stats[:,2]-stats[:,3]).sum()
        with path.open('rb') as f:
            for start in range(0,nr,BLOCK):
                chunk = np.fromfile(f,dtype=DT,count=min(BLOCK,nr-start))
                ids = chunk['id']
                assert (ids > 0).all() and (ids <= N).all()
                assert (chunk['mask']>0).all() and (chunk['mask']<32).all()
                assert np.isfinite(chunk['state']).all() and (chunk['state'][:,6]>0).all()
                table[ids] = chunk
                count += len(chunk)
    # With N records for N IDs, coverage also proves uniqueness.
    assert count == N and (table['mask'][1:] > 0).all()
    assert row[29] == tally[:,1].sum()
    mask_histogram = np.bincount(table['mask'][1:],minlength=32)
    assert (BITS-1)@mask_histogram + tally[:,2].sum() == row[29]
    return table,dict(ids=count,free=free,revisits=int(row[29]),by_level=tally.tolist(),
                      masks={str(k):int(v) for k,v in enumerate(mask_histogram) if v})


def compare(phase):
    a, left = load(8,phase)
    b, right = load(32,phase)
    changed = np.zeros(7,dtype=np.int64)
    maximum = np.zeros(7)
    summed = np.zeros(7)
    transitions = np.zeros(32*32,dtype=np.int64)
    levels = np.zeros(21*21,dtype=np.int64)
    velocity_norm = 0.
    velocity_peak = 0.
    examples = []
    for start in range(1,N+1,BLOCK):
        u,v = a[start:start+BLOCK], b[start:start+BLOCK]
        np.testing.assert_array_equal(u['id'],v['id'])
        dx = v['state']-u['state']
        dx[:,:3] -= np.rint(dx[:,:3])
        changed += np.count_nonzero(dx,axis=0)
        maximum = np.maximum(maximum,np.max(abs(dx),axis=0))
        summed += np.sum(dx*dx,axis=0)
        velocity_norm += np.sum(u['state'][:,3:6]**2)
        velocity_peak = max(velocity_peak, np.max(abs(u['state'][:,3:6])))
        transitions += np.bincount(u['mask']*32+v['mask'],minlength=32*32)
        levels += np.bincount(u['level']*21+v['level'],minlength=21*21)
        for i in np.flatnonzero(u['mask']!=v['mask'])[:max(0,6-len(examples))]:
            examples.append(dict(id=int(u['id'][i]),mask=[int(obj['mask'][i]) for obj in (u,v)],
                                 level=[int(obj['level'][i]) for obj in (u,v)],difference=dx[i].tolist()))
    def cross(array,n):
        return [[int(k//n),int(k%n),int(array[k])] for k in np.flatnonzero(array)]
    delta = np.array(right['by_level'])-np.array(left['by_level'])
    assert delta[:,1].sum() == right['revisits']-left['revisits']
    return dict(by_rank_count={'8':left,'32':right}, delta_by_level=delta.tolist(),
                visits_delta=right['revisits']-left['revisits'],
                mask_transitions=cross(transitions,32),level_transitions=cross(levels,21),
                different_level_ids=int(N-np.trace(levels.reshape(21,21))),
                different_mask_ids=int(N-np.trace(transitions.reshape(32,32))),
                mask_examples=examples,changed_components=changed.tolist(),
                max_absolute_change=maximum.tolist(),rms_change=np.sqrt(summed/N).tolist(),
                velocity_relative_l2=float(np.sqrt(summed[3:6].sum()/velocity_norm)),
                velocity_max_over_peak=float(max(maximum[3:6])/velocity_peak))


if __name__ == '__main__':
    assert not sys.flags.optimize and DT.itemsize == 64 and sys.byteorder == 'little'
    report = dict(eligible_for_production=False, step=572,
                  levels=list(range(8,13)),components=['x','y','z','vx','vy','vz','mass'],
                  columns=['visits','revisits','same_level_revisits','reception_counts'],
                  phases={phase:compare(phase) for phase in PHASES})
    print(json.dumps(report,indent=2,allow_nan=False))
