"""Compare G451 gas velocities and gravitational acceleration at every AMR leaf."""
from dataclasses import replace
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_scale import read, write
from check_qumond_cosmo_step import records
from g451_repack import ZOOM, check_schema, source_record


def coordinates(mesh, level, ranks, expected):
    counts = mesh['ngrid_per_cpu'][:]
    assert counts.shape == (ranks,) and min(counts) >= 0
    assert int(counts.sum()) == expected == mesh.attrs['ngrid_total'].item()
    # Each oct centre has odd integer coordinates on the child lattice.
    # Encode its parent on the coarser lattice without rounding or hashing.
    key = np.zeros(expected, dtype=np.int64)
    for axis in (1, 2, 3):
        value = mesh[f'xg_{axis}'][:]*(1 << level)
        index = value.astype(np.int64)
        assert np.array_equal(index, value) and np.all(index % 2 == 1)
        assert np.all((index > 0) & (index < 1 << level))
        key = (key << (level-1)) + (index >> 1)
    return key


def align(a, b, level, expected, ranks=(16, 64)):
    x = coordinates(a, level, ranks[0], expected)
    y = coordinates(b, level, ranks[1], expected)
    p, q = np.argsort(x), np.argsort(y)
    assert np.all(np.diff(x[p]) > 0) and np.array_equal(x[p], y[q])
    order = np.empty_like(p)
    order[p] = q
    flags = a['son_flag'][:].reshape(expected, 8)
    assert np.all((flags == 0) | (flags == 1))
    assert np.array_equal(flags, b['son_flag'][:].reshape(expected, 8)[order])
    return order, flags == 0


def stats(a, b):
    assert a.size == b.size > 0 and np.isfinite(a).all() and np.isfinite(b).all()
    peak = float(np.max(abs(a)))
    delta = float(np.max(abs(b-a)))
    return dict(max_abs=delta, peak=peak, scaled=delta/max(peak, 1.e-30))


def vector_stats(ref2, other2, delta2, selected):
    left, right, diff = (v[selected] for v in (ref2, other2, delta2))
    if not left.size:
        return None
    peak = float(np.sqrt(left.max()))
    nonzero = left > 0
    return dict(count=int(left.size), norm2=float(left.sum()), other_norm2=float(right.sum()),
                delta2=float(diff.sum()), peak=peak, max_abs=float(np.sqrt(diff.max())),
                max_scaled=float(np.sqrt(diff.max())/max(peak, 1.e-30)),
                max_fractional=float(np.sqrt((diff[nonzero]/left[nonzero]).max(initial=0.))),
                zero_reference=int((~nonzero).sum()))


def level_fields(a, b, name, order, mask, tracer_slot=19):
    count = int(mask.sum())
    def data(group, field):
        path = f'{group}/{name}/{field}'
        return a[path][:].reshape(-1, 8)[mask], b[path][:].reshape(-1, 8)[order][mask]

    gas = {}
    rho = data('hydro', 'uold_1')
    assert min(x.min() for x in rho) > 0
    gas['uold_1'] = stats(*rho)
    tracer_field = f'uold_{tracer_slot}'
    tracer = data('hydro', tracer_field)
    gas[tracer_field] = stats(*tracer)
    selected = tracer[0] > .5*rho[0]
    assert np.array_equal(selected, tracer[1] > .5*rho[1])
    assert np.all((tracer[0]/rho[0] >= -1.e-7) & (tracer[0]/rho[0] <= 1.+1.e-7))
    del tracer
    vectors = {}
    for key, group, prefix, start in [('velocity', 'hydro', 'uold_', 2),
                                      ('acceleration', 'gravity', 'f_', 1)]:
        ref2, other2, delta2 = np.zeros((3, count))
        for k in range(start, start+3):
            field = prefix+str(k)
            x, y = data(group, field)
            gas[field] = stats(x, y)
            if key == 'velocity':
                x /= rho[0]
                y /= rho[1]
            ref2 += x*x
            other2 += y*y
            delta2 += (y-x)**2
            del x, y
        vectors[key] = dict(all=vector_stats(ref2, other2, delta2, slice(None)),
                            zoom=vector_stats(ref2, other2, delta2, selected))
        del ref2, other2, delta2
    del rho
    gas['phi'] = stats(*data('gravity', 'phi'))
    for k in range(5, tracer_slot):
        gas[f'uold_{k}'] = stats(*data('hydro', f'uold_{k}'))
    return dict(leaves=count, tagged=int(selected.sum()), fields=gas, vectors=vectors)


def combine(levels, kind, region, ranks=(16, 64)):
    data = [(8.**(-lev), row['vectors'][kind][region]) for lev, row in levels.items()
            if row['vectors'][kind][region] is not None]
    assert data
    norm, other, diff = [sum(vol*v[key] for vol, v in data) for key in ('norm2', 'other_norm2', 'delta2')]
    assert norm > 0 and other > 0
    volume = sum(vol*v['count'] for vol, v in data)
    rms = {f'rms{n}': (s/volume)**.5 for n, s in zip(ranks, (norm, other))}
    return dict(cells=sum(v['count'] for _, v in data), volume=volume,
                relative_l2=(diff/norm)**.5, **rms,
                max_scaled=max(v['max_scaled'] for _, v in data),
                max_fractional=max(v['max_fractional'] for _, v in data),
                zero_reference=sum(v['zero_reference'] for _, v in data))


def match(a, b, step, ranks=(16, 64)):
    assert ranks in ((16, 64), (16, 128))
    levels = sorted(int(s.split('_')[1]) for s in a['amr'])
    assert levels == list(range(1, levels[-1]+1)) and 8 <= levels[-1] <= 20
    spec = replace(ZOOM['q'], levels=range(1, levels[-1]+1))
    for f, n in zip((a, b), ranks, strict=True):
        check_schema(f, 'q', n, step, spec)
        source_record(f, 'q', spec, n)
        h = f['header'].attrs
        assert h['qumond_previous_step'].item() == step-1
        assert h['nvar'].item() == 19 and h['qumond_source_mode'].item() == 127
    for k in ('time', 'aexp', 'qumond_proper_time', 'qumond_accelerations'):
        np.testing.assert_allclose(a['header'].attrs[k], b['header'].attrs[k], rtol=1.e-12, atol=1.e-14)
    expected, moved, by_level = 1, 0, {}
    for lev in levels:
        name = f'level_{lev}'
        order, leaf = align(a['amr'][name], b['amr'][name], lev, expected, ranks)
        moved += int(np.count_nonzero(order != np.arange(expected)))
        expected = int(leaf.size-leaf.sum())
        if not leaf.any():
            continue
        assert lev >= 8
        by_level[lev] = level_fields(a, b, name, order, leaf)
        print('matched', lev, by_level[lev]['leaves'], flush=True)
    assert expected == 0 and moved > 0
    result = dict(step=step, aexp=a['header'].attrs['aexp'].item(), permuted_oct_rows=moved,
                  levels=by_level,
                  max_field_scaled=max(v['scaled'] for row in by_level.values() for v in row['fields'].values()))
    for kind in ('velocity', 'acceleration'):
        result[kind] = {region: combine(by_level, kind, region, ranks) for region in ('all', 'zoom')}
    return result


def main(mode):
    assert not sys.flags.optimize and mode in ('control', 'paired')
    control = mode == 'control'
    step = 621 if control else 625
    name = '00004' if control else '00005'
    paths = [Path(f'mesh{n}/output_{name}/data_{name}.h5') for n in (16, 64)]
    assert not paths[0].samefile(paths[1])
    with h5py.File(paths[0], 'r') as a, h5py.File(paths[1], 'r') as b:
        result = match(a, b, step)
    write('cells.json', result)
    acc = result['acceleration']
    assert acc['all']['volume'] == 1.
    for n in (16, 64):
        logs = read(f'history{n}.json')
        if control:
            last = read('original.json')
            # The original checkpoint preceded the new cold-start gravity solve.
            rows = records(Path('mesh16/rank_0.log').read_text(), 'RAR_QUMOND_PUBLICATION_V1', 10)
            field = rows[rows[:, 0] == step-1][-1]
        else:
            last = read(f'{n}/summary.json')
            field = logs['fields'][-1]
            np.testing.assert_allclose(last['aexp'], logs['native']['after_native_birth'][-1][1], rtol=1.e-11, atol=0)
            assert field[0] == step-1
        assert last['step'] == step and last['leaves'] == acc['all']['cells'] == field[2]
        assert last['tagged_leaves'] == acc['zoom']['cells'] > 0
        np.testing.assert_allclose(result['aexp'], last['aexp'], rtol=1.e-11, atol=0)
        np.testing.assert_allclose(acc['all'][f'rms{n}'], field[9], rtol=1.e-7, atol=0)
    bound = 0. if control else 1.e-7
    assert result['max_field_scaled'] <= bound
    for key in ('acceleration', 'velocity'):
        for value in result[key].values():
            assert value['max_scaled'] <= bound and value['relative_l2'] <= bound


if __name__ == '__main__':
    main(sys.argv[1])
