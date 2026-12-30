"""Compare the original G451 LCDM file and native restarts across MPI layouts."""
from dataclasses import replace
import hashlib
from pathlib import Path
import re
import sys

import h5py
import numpy as np

from check_qumond_cosmo_step import records
from g451_q4_cells import align, combine, level_fields
from g451_repack import ZOOM, check_schema, stored_values, verify_source
from g451_scale import cost, lcdm_visit_check, read, write

RANKS = (8, 32)
N = ZOOM['l'].cdm


def unique_order(p):
    """A dense inverse map verifies that every original ID occurs exactly once."""
    ids = stored_values(p['identity'])
    assert ids.shape == (N,) and ids.min() == 1 and ids.max() == N
    order = np.full(N, -1, dtype=np.int32)
    order[ids-1] = np.arange(N, dtype=np.int32)
    assert order.min() >= 0 and np.all(p['ptypep'][:] == 0)
    np.testing.assert_array_equal(ids[order], np.arange(1, N+1, dtype=np.int64))
    return order


def particle_vectors(a, b, left, right, name, light):
    norm2 = np.zeros(N)
    change2 = np.zeros(N)
    for k in range(1, 4):
        u, v = a[f'{name}_{k}'][:][left], b[f'{name}_{k}'][:][right]
        assert np.isfinite(u).all() and np.isfinite(v).all()
        v -= u
        if name == 'x':
            v -= np.rint(v)
        norm2 += u*u
        change2 += v*v
        del u, v
    out = {}
    for region, select in (('all', slice(None)), ('lightest', light)):
        row = change2[select]
        item = dict(count=int(row.size), changed=int(np.count_nonzero(row)),
                    max_abs=float(np.sqrt(row.max())), rms=float(np.sqrt(row.mean())))
        if name == 'v':
            ref = norm2[select]
            assert ref.sum() > 0
            item.update(relative_l2=float(np.sqrt(row.sum()/ref.sum())))
        out[region] = item
    return out


def particles(a, b):
    left, right = unique_order(a), unique_order(b)
    mass = a['mass'][:][left]
    assert np.isfinite(mass).all() and mass.min() > 0
    np.testing.assert_array_equal(mass, b['mass'][:][right])
    light = mass == mass.min()
    record = dict(count=N, mass_by_id_sha256=hashlib.sha256(mass).hexdigest(),
                  lightest_mass=float(mass.min()), total_mass=float(mass.sum()),
                  levels_changed=int(np.count_nonzero(a['levelp'][:][left] != b['levelp'][:][right])))
    del mass
    for key, name in (('position', 'x'), ('velocity', 'v')):
        record[key] = particle_vectors(a, b, left, right, name, light)
    return record


def snapshot(a, b, step, ranks=RANKS):
    assert ranks in ((8, 32), (8, 128))
    levels = sorted(int(s.split('_')[1]) for s in a['amr'])
    assert levels == list(range(1, levels[-1]+1)) and 8 <= levels[-1] <= 20
    spec = replace(ZOOM['l'], levels=range(1, levels[-1]+1))
    for f, n in zip((a,b), ranks):
        check_schema(f, 'l', n, step, spec)
        assert f['header'].attrs['nvar'].item() == 18
    source = verify_source(a,b,'l',spec,*ranks)
    for k in ('time', 'aexp'):
        np.testing.assert_allclose(a['header'].attrs[k], b['header'].attrs[k], rtol=1.e-11, atol=1.e-14)
    expected, moved, by_level = 1, 0, {}
    for lev in levels:
        name = f'level_{lev}'
        order, leaf = align(a['amr'][name], b['amr'][name], lev, expected, ranks)
        moved += int(np.count_nonzero(order != np.arange(expected)))
        expected = int(leaf.size-leaf.sum())
        if leaf.any():
            assert lev >= 8
            by_level[lev] = level_fields(a, b, name, order, leaf, tracer_slot=18)
            print('matched', lev, by_level[lev]['leaves'], flush=True)
    assert expected == 0 and moved > 0
    result = dict(step=step, aexp=a['header'].attrs['aexp'].item(), permuted_oct_rows=moved,
                  levels=by_level, source=source,
                  max_field_scaled=max(v['scaled'] for row in by_level.values() for v in row['fields'].values()))
    for kind in ('velocity', 'acceleration'):
        result[kind] = {region: combine(by_level, kind, region, ranks) for region in ('all', 'zoom')}
    write('cells.json', result)
    assert result['acceleration']['all']['volume'] == 1.
    assert result['acceleration']['zoom']['cells'] > 0
    p = particles(a['particles'], b['particles'])
    write('particles.json', p)
    return result, p


def history(n):
    log = Path(f'{n}/rank_0.log').read_text()
    assert 'Run completed' in log
    np.testing.assert_array_equal(records(log, 'RAR_LCDM_PRIMORDIAL_RESTART_TEST_V1', 2), [[n,572]])
    np.testing.assert_array_equal(records(log, 'RAR_LCDM_RESTORED_DM_V1', 1), [[N]])
    if n == 8:
        assert 'streaming restore with saved Hilbert ownership' in log
        assert 'RAR_LCDM_REPARTITION_V1' not in log
    else:
        np.testing.assert_array_equal(records(log, 'RAR_LCDM_REPARTITION_V1', 2), [[8,n]])
        assert 'Variable-ncpu restart block done, entering time step' in log
        assert 'Particle redistribution done.' in log
    times = [float(v) for v in re.findall(r'Time elapsed since last coarse step:\s+(\S+)\s+s', log)]
    total = [float(v) for v in re.findall(r'Total running time:\s+(\S+)\s+s',log)]
    assert len(total) == len(times) == 4 and min(times)>0
    np.testing.assert_allclose(np.diff(total),times[1:],rtol=0,atol=.03)
    mg = [[int(l),int(k),float(v)] for l,k,v in
          re.findall(r'==> Level=\s*(\d+) Step=\s*(\d+) Error=\s*(\S+)', log)]
    assert mg and np.isfinite(mg).all() and min(l for l,_,_ in mg) >= 9
    text = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*', 'RAR_GLOBAL_INVENTORY_V1', log)
    rows = records(text,'RAR_GLOBAL_INVENTORY_V1after_cooling',33)
    assert rows.shape == (4,33) and (np.diff(rows[:,1])>0).all()
    result = dict(ranks=n, seconds=times, mean_excluding_first=sum(times[1:])/3,
                  cost=cost(rows, times, total[-1], n), cumulative_s=total,
                  gas=rows.tolist(), mg_level_iterations_residual=mg)
    write(f'history{n}.json', result)
    return log, rows, result


def main(control, ranks=RANKS):
    assert ranks in ((8, 32), (8, 128))
    step, index = (572, '00003') if control else (576, '00004')
    files = [Path(f'{n}/output_{index}/data_{index}.h5') for n in ranks]
    assert not files[0].samefile(files[1])
    with h5py.File(files[0], 'r') as a, h5py.File(files[1], 'r') as b:
        mesh, p = snapshot(a,b,step,ranks)
    acc = mesh['acceleration']
    for n in ranks:
        meta = read('8/summary.json' if control else f'{n}/summary.json')
        assert meta['step'] == step and meta['leaves'] == acc['all']['cells']
        assert meta['tagged_leaves'] == acc['zoom']['cells'] and meta['particles'] == p['count']
        assert meta['active_stars'] == meta['sinks'] == 0
        np.testing.assert_allclose(meta['aexp'], mesh['aexp'], rtol=1.e-11, atol=0)
    if control:
        assert mesh['max_field_scaled'] == 0. and p['levels_changed'] == 0
        for field in ('position','velocity'):
            assert p[field]['all']['changed'] == 0
        return
    base_log, base, t8 = history(8)
    new_log, trial, high = history(ranks[1])
    visits = lcdm_visit_check(base_log, new_log, base, trial)
    np.testing.assert_array_equal(base[:,[0,2,21,22]],trial[:,[0,2,21,22]])
    np.testing.assert_allclose(base[:,1],trial[:,1],rtol=1.e-11,atol=0)
    fields = [i for i in range(3,33) if i != visits['column']]
    np.testing.assert_allclose(base[:,fields],trial[:,fields],rtol=1.e-7,atol=1.e-25)
    for data in (base,trial):
        np.testing.assert_allclose(data[-1,1],mesh['aexp'],rtol=1.e-11,atol=0)
    speed = t8['mean_excluding_first']/high['mean_excluding_first']
    write('comparison.json', dict(speedup=speed, core_hour_ratio=ranks[1]/ranks[0]/speed, visits=visits,
          acceleration=acc, gas_velocity=mesh['velocity'], particles=p,
          max_field_scaled=mesh['max_field_scaled']))


if __name__ == '__main__':
    assert not sys.flags.optimize and sys.argv[1] in ('control', 'paired')
    main(sys.argv[1] == 'control')
