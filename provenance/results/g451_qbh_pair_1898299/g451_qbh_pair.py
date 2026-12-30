"""Check two live QUMOND black holes across a change in MPI size."""
import json
from pathlib import Path
import shutil
import sys

import h5py
import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g451_live_header import counts
from g451_repack import STELLAR, stored_values, verify_source
from g451_stellar_ranks import align, grids, metric, records, star_table

INPUT = Path('baseline/continuous/output_00001')
EQUAL = np.testing.assert_array_equal
CLOSE = np.testing.assert_allclose


def negatives():
    """Make three disposable copies, each with one invalid value."""
    root = Path.cwd()
    assert root.name.startswith('g451_qbh_pair_')
    assert root.parent == Path('/gpfs/kjhan/RAR_QUMOND/runs')
    assert (INPUT / 'COMPLETE').read_text().strip() == '00001'
    manifest = {}
    for name in ('sign', 'history', 'mass'):
        dest = root / name / INPUT.name
        assert dest.parent.resolve() == dest.parent and dest.parent.is_dir()
        shutil.copytree(INPUT, dest)
        path = dest / 'data_00001.h5'
        assert not path.samefile(INPUT / path.name) and path.stat().st_nlink == 1
        with h5py.File(path, 'r+') as f:
            ids = f['particles/identity']
            full = stored_values(ids)
            j = int(np.flatnonzero(full == -1)[0])
            if name == 'sign':
                full[j] = 2**32 - 1
                ids.id.write(h5py.h5s.ALL, h5py.h5s.ALL, full, mtype=ids.id.get_type())
                EQUAL(stored_values(ids), full)
                manifest[name] = dict(index=j, previous=-1, replacement=int(full[j]))
            elif name == 'history':
                attrs = f['sinks'].attrs
                assert attrs['nindsink'].item() == 2
                attrs.modify('nindsink', np.full_like(attrs['nindsink'], 3))
                assert attrs['nindsink'].item() == 3
                manifest[name] = dict(previous=2, replacement=3)
            else:
                mass = f['particles/mass']
                before = float(mass[j])
                assert before > 0
                mass[j] = 2 * before
                manifest[name] = dict(index=j, previous=before, replacement=float(mass[j]))
    return manifest


def ledger(folder, n):
    logs = [(folder / f'rank_{i}.log').read_text() for i in range(n)]
    steps = np.arange(4, 8)
    def rows(tag, size):
        return np.asarray([row for text in logs for row in records(text, tag, size)])
    def root(tag, size):
        return np.asarray(records(logs[0], tag, size))
    def inventory(tag):
        r = root('RAR_GLOBAL_INVENTORY_V1' + tag, 34)
        EQUAL(r[:, 0], steps)
        EQUAL(r[:, 2], 19)
        EQUAL(r[:, [23, 24, 31, 32]], 0)
        EQUAL(r[:, 33], 2)
        CLOSE(r[:, 28], r[:, 29], rtol=1e-10, atol=0)
        return r
    before = inventory('before_native_return')
    pre = inventory('before_native_seed')
    end = inventory('after_native_birth')
    dt = root('RAR_QUMOND_EVOLVE_END_V1', 5)
    EQUAL(dt[:, 0], steps)
    CLOSE(dt[:, 3], .05, rtol=0, atol=1e-14)
    fields = root('RAR_QUMOND_PUBLICATION_V1', 10)
    residual = float(abs(fields[:, 5:7]).max())
    assert len(fields) >= 9 and residual <= 1e-9 and abs(fields[:, 7]).max() <= 1e-12
    event = rows('RAR_NATIVE_SINK_ACCRETION_V1', 52)
    assert np.isin(event[:, 0], steps).all() and np.isin(event[:, 3], (1, 2)).all()
    assert (event[:, 7:9] >= 0).all()
    CLOSE(event[:, 8], event[:, 7] * (1-event[:, 9]), rtol=1e-10, atol=1e-30)
    acc = np.array([[event[(event[:, 0] == k) & (event[:, 3] == j), 7:9].sum(axis=0)
                     for j in (1, 2)] for k in steps])
    gross, net = acc.sum(axis=1).T
    CLOSE(pre[:, 29] - before[:, 29], net, atol=2e-21, rtol=1e-8)
    # Cloud particles are samples of a single physical body, not extra mass.
    drift = end[:, [3, 26, 29]].sum(axis=1) + np.cumsum(gross-net) - before[0, [3, 26, 29]].sum()
    assert abs(drift).max() < 2e-11
    agn = rows('RAR_AGN_LOCATION_V1', 23)
    CLOSE(agn[:, 16].sum(), agn[:, 22].sum(), rtol=1e-8, atol=1e-24)
    assert agn[:, 16].sum() > 0 and (acc[:, :, 1].sum(axis=0) > 0).all()
    birth = rows('RAR_STELLAR_BIRTH_V1', 13)
    born = {int(row[3]): int(row[0]) for row in birth if row[0] < 8}
    assert len(born) == 32 and set(born.values()) <= set(steps)
    return dict(gas=end[:, 3].tolist(), stars=end[:, 25].tolist(), bh=end[:, 29].tolist(),
                accretion=acc.tolist(), agn_cells=len(agn), energy=float(agn[:, 16].sum()),
                energy_in_gas=float(agn[:, 22].sum()), max_drift=float(abs(drift).max()),
                max_residual=residual, fields=len(fields)), born


def inspect(f, first, ranks, step):
    h = f['header'].attrs
    assert h['nstep_coarse'].item() == h['qumond_source_generation'].item() == step
    assert h['ncpu'].item() == ranks and h['qumond_source_mode'].item() == 127
    assert h['nvar'].item() == 19 and h['qumond_birth_level'].item() == 5
    s, p = f['sinks'], f['particles']
    assert s.attrs['nsink'].item() == s.attrs['nindsink'].item() == 2
    EQUAL(s['idsink'][:], [1, 2])
    assert s.attrs['agn_state_schema'].item() == 2
    ids = stored_values(p['identity'])
    tags = p['ptypep'][:]
    assert np.isin(tags, (1, 2)).all() and (ids[tags == 1] > 0).all()
    EQUAL(np.unique(ids[tags == 2], return_counts=True), ([-2, -1], [2109, 2109]))
    mass = p['mass'][:]
    assert np.all(mass > 0)
    cloud = [mass[ids == -k].sum() for k in (1, 2)]
    CLOSE(cloud, s['msink'][:], rtol=1e-12, atol=0)
    source = verify_source(first, f, 'q', STELLAR['q'], 4, ranks)
    return dict(mass=s['msink'][:].tolist(), cloud_mass=cloud, source=source,
                stars=len(star_table(p)), aexp=h['aexp'].item())


def clouds(p, q):
    report = {}
    for k in (-1, -2):
        def points(g):
            ix = np.flatnonzero(stored_values(g['identity']) == k)
            return ix, np.column_stack([g[f'x_{d}'][:][ix] for d in (1, 2, 3)]) % 1.
        i, a = points(p)
        j, b = points(q)
        dist, pairs = cKDTree(b, boxsize=1).query(a, k=2)
        assert len(i) == len(j) == len(set(pairs[:, 0])) == 2109
        assert (dist[:, 0] < dist[:, 1]).all()
        j = j[pairs[:, 0]]
        report[k] = dict(count=len(i), max_position=float(dist[:, 0].max()),
                         fields={key: metric(p[key][:][i], q[key][:][j]) for key in
                                 ('mass', 'v_1', 'v_2', 'v_3', 'ptypep')})
    return report


def counters(folder):
    text = (folder / 'rank_0.log').read_text()
    result = {}
    for tag in ('before_native_return', 'before_native_seed', 'after_native_seed', 'after_native_birth'):
        rows = np.array(records(text, 'RAR_GLOBAL_INVENTORY_V1' + tag, 34))
        EQUAL(rows[:, 0], np.arange(4, 8))
        # 19 gas fields, leaf count, then the particle inventory.
        result[tag] = {key: rows[:, i].tolist() for i, key in (
            (23, 'dm_count'), (24, 'dm_mass'), (25, 'stars'), (27, 'clouds'),
            (30, 'repeat_visits'), (31, 'broken_links'), (32, 'unknown_mass'))}
    return result


def audit_counter(folder, b):
    previous = Path('previous') / folder
    before = counters(previous)
    after = counters(folder)
    for tag, row in after.items():
        for key in ('dm_mass', 'dm_count', 'repeat_visits', 'broken_links', 'unknown_mass'):
            EQUAL(row[key], 0)
        EQUAL(row['clouds'], 4218)
        EQUAL(row['stars'], before[tag]['stars'])
        EQUAL(row['clouds'], before[tag]['clouds'])
        EQUAL(before[tag]['dm_mass'], 0)
    log = (folder / 'rank_0.log').read_text()
    for phase in ('before_native_seed', 'after_native_seed'):
        stamps = [line.split()[-1] for line in log.splitlines()
                  if 'RAR_MERGED_QUMOND_SEED_V1 ' + phase in line]
        assert stamps == ['4', '5', '6', '7']
    # Both jobs used the same reader. Test all field and particle arrays
    # independently before inferring the effect of the diagnostic change.
    agreement = {}
    with h5py.File(previous / 'output_00002/data_00002.h5') as old:
        for name in ('hydro', 'gravity', 'sinks', 'particles', 'amr'):
            diffs = {}
            def check(key, item):
                if isinstance(item, h5py.Dataset):
                    other = b[name][key]
                    if key == 'identity':
                        x, y = stored_values(item), stored_values(other)
                    else:
                        x, y = item[()], other[()]
                    diffs[key] = metric(x, y)
            old[name].visititems(check)
            assert diffs
            agreement[name] = dict(total=len(diffs), changed={k: v for k, v in diffs.items() if not v['exact']})
    return dict(previous=before, current=after, arrays=agreement)


def compare():
    names = ('baseline/continuous', 'baseline/reference', 'reference', 'doubled')
    result = dict(outputs={}, comparisons={})
    with h5py.File(INPUT / 'data_00001.h5') as first, \
            h5py.File('reference/output_00002/data_00002.h5') as a:
        result['initial'] = inspect(first, first, 4, 4)
        saved = star_table(first['particles'])
        assert len(saved) == 33
        ref, births = ledger(Path('reference'), 4)
        for name in names:
            dest = Path(name) / 'output_00002'
            n = 8 if name == 'doubled' else 4
            meta = counts(dest)
            assert meta['match']
            with h5py.File(dest / 'data_00002.h5') as b:
                out = inspect(b, first, n, 8)
                out['counts'] = meta
                assert out['stars'] == 65
                result['outputs'][name] = out
                if name != 'baseline/continuous':
                    history, born = ledger(Path(name), n)
                    out['history'] = history
                    CLOSE(history['bh'][-1], sum(out['mass']), rtol=1e-10, atol=0)
                    CLOSE(np.array(history['accretion'])[:, :, 1].sum(axis=0),
                          np.array(out['mass'])-result['initial']['mass'], rtol=1e-8, atol=2e-21)
                if name in ('reference', 'doubled'):
                    out['counter'] = audit_counter(Path(name), b)
                if name == 'reference':
                    continue
                assert set(a['sinks']) == set(b['sinks'])
                p, q = a['particles'], b['particles']
                old, _ = align(p, q, 1, saved)
                new, mapping = align(p, q, 1, saved, True)
                assert old['count'] == 33 and new['count'] == 32 and old['changed_ids'] == 0
                data = dict(saved=old, born=new, clouds=clouds(p, q), grid=grids(a, b),
                            sinks={k: metric(a['sinks'][k][:], b['sinks'][k][:]) for k in a['sinks']},
                            clock={k: metric(a['header'].attrs[k], b['header'].attrs[k]) for k in
                                   ('time', 'qumond_proper_time', 'aexp', 'nstep_coarse', 'qumond_source_generation')})
                if name != 'baseline/continuous':
                    assert {mapping[i]: s for i, s in births.items()} == born
                    data['events'] = {key: metric(ref[key], history[key]) for key in
                                      ('gas', 'stars', 'bh', 'accretion', 'energy', 'energy_in_gas', 'agn_cells')}
                result['comparisons'][name] = data
    return result


if __name__ == '__main__':
    assert __debug__ and len(sys.argv) == 2
    print(json.dumps({'negatives': negatives, 'compare': compare}[sys.argv[1]](),
                     indent=2, allow_nan=False))
