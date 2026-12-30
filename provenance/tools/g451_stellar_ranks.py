"""Measure MPI migration on the archived gas, stellar and AGN controls."""
from pathlib import Path
import json
import math
import re
import struct
import sys

import h5py
import numpy as np
from scipy.spatial import cKDTree

# Read only sibling modules staged from the same Git revision under python -I.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from g451_repack import STELLAR, stored_values, verify_source


def records(text, tag, n):
    def number(x):
        return float(re.sub(r'^([-+0-9.]+)([-+]\d{3})$', r'\1E\2', x.replace('D', 'E')))
    out = [[number(v) for v in part.split(None, n)[:n]] for part in text.split(tag)[1:]]
    assert all(len(row) == n and all(map(math.isfinite, row)) for row in out), tag
    return out


def metric(x, y):
    a, b = np.asarray(x), np.asarray(y)
    assert a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
    delta = float(np.max(abs(a.astype(float) - b.astype(float)), initial=0.))
    scale = float(np.max(abs(a), initial=0.))
    return dict(absolute=delta, scaled=delta/max(scale, 1e-30), exact=bool(np.array_equal(a, b)))


def star_table(p):
    table = {}
    ids = stored_values(p['identity'])
    for j in np.flatnonzero(p['ptypep'][:] == 1):
        i = int(ids[j])
        assert i > 0 and i not in table
        table[i] = (struct.pack('>d', p['indtab'][j]).hex().upper(), p['mp0'][j], p['mass'][j], p['metallicity'][j])
    assert len(table) == p.attrs['nstar_tot'].item()
    return table


def history(root, ranks, start, end, init, last, q):
    updates, born, returns, heat, elements = {}, {}, [], [], []
    transferred = 0
    for rank in range(1, ranks+1):
        text = (root/f'rank_{rank-1}.log').read_text()
        for row in records(text, 'RAR_STELLAR_BIRTH_V1', 13):
            if row[0] >= end:
                continue
            key = int(row[3])
            assert key not in born and key not in init and row[0] >= start
            born[key] = int(row[0])
            assert math.isclose(last[key][1], row[6], rel_tol=2e-7)
        events = records(text, 'RAR_POPIII_V1', 12)
        tags = [s.splitlines()[0].split() for s in text.split('RAR_POPIII_ID_V1')[1:]]
        gas = records(text, 'RAR_STELLAR_COMMIT_V1', 29 if q else 28)
        ledger = {tuple(row[:5]): row for row in gas}
        assert len(ledger) == len(gas) and len(events) == len(tags)
        e = records(text, 'RAR_STELLAR_ELEMENT_V1', 9)
        assert len(e) == 11 * len(gas)
        for j, row in enumerate(gas):
            assert math.isclose(row[6], row[10], abs_tol=1e-18, rel_tol=1e-8)
            for k, a in enumerate(e[11*j:11*j+11]):
                assert a[:5] == row[:5] and a[5:7] == [k+1, k+7]
                assert min(a[7:]) >= 0 and math.isclose(a[7], a[8], rel_tol=1e-8)
                assert math.isclose(a[8], row[16+k], abs_tol=1e-25, rel_tol=1e-12)
            elements.append(row[16:27])
        for marker, row in zip(tags, events):
            task, level, slot, cell, ident, step, owner, tick = map(int, marker[:8])
            assert len(marker) == 10 and rank == task and 1 <= owner <= ranks
            assert row[:4] == [rank, level, slot, cell] and start <= step < end
            assert (ident, step) not in updates and ident in last
            g = ledger[tuple(row[:5])]
            assert math.isclose(row[8], g[10]*g[7], rel_tol=1e-8, abs_tol=1e-18)
            if row[8] > 0:
                E = (g[14]-math.fsum(u*u for u in g[11:14])/(2*g[10]))*g[9]
                assert math.isclose(E, row[9], rel_tol=1e-7)
                returns.append(row[8])
                heat.append(row[9])
                transferred += int(rank != owner)
            else:
                assert row[8] == row[9] == 0 and g[10:15] == [0.]*5
            updates[ident, step] = (marker[8], marker[9], tick, row[8], row[9])
    assert init.keys() <= last.keys() and born.keys() == last.keys() - init.keys()
    prev = {i: v[0] for i, v in init.items()}
    for (ident, step), row in sorted(updates.items()):
        assert prev.get(ident, '0'*16) == row[0] and int(row[1], 16) > int(row[0], 16)
        prev[ident] = row[1]
    for ident in init:
        assert last[ident][1] == init[ident][1]
        if init[ident][3] == 0:
            assert all((ident, s) in updates for s in range(start, end))
            assert prev[ident] == last[ident][0]
    assert heat and len(born) > 0
    assert len(elements) == len(init)*(end-start) + sum(end-step-1 for step in born.values())
    stats = dict(start_stars=len(init), end_stars=len(last), births=len(born),
                 initial_primordial_updates=sum(i in init for i,s in updates), primordial_updates=len(updates),
                 positive_returns=len(returns), remote_positive=transferred, commits=len(elements),
                 returned_msun=math.fsum(returns), energy_erg=math.fsum(heat),
                 gas_elements=np.sum(elements, axis=0).tolist())
    if q:
        text = (root/'rank_0.log').read_text()
        fields = np.array(records(text, 'RAR_QUMOND_PUBLICATION_V1', 10))
        clocks = np.array(records(text, 'RAR_QUMOND_EVOLVE_END_V1', 5))
        np.testing.assert_array_equal(clocks[:, 0], np.arange(start, end))
        np.testing.assert_allclose(clocks[:, 3], .0025, rtol=0, atol=1e-14)
        assert len(fields) >= 17 and np.max(abs(fields[:, 5:7])) <= 1e-9
        assert np.max(abs(fields[:, 7])) <= 1e-12
        stats.update(fields=len(fields), max_residual=float(np.max(abs(fields[:, 5:7]))))
    else:
        bh = [json.loads(line) for line in (root/'agn_coarse_state_v1.jsonl').read_text().splitlines()]
        assert [r['nstep_coarse'] for r in bh] == list(range(start+1, end+1))
        assert all(r['sink_id'] == 1 and r['mass_msun'] > 0 for r in bh)
        stats['bh_mass_msun_before_feedback'] = [r['mass_msun'] for r in bh]
    return stats, updates, born


def grids(a, b):
    errors = {}
    assert set(a['amr']) == set(b['amr'])
    for lvl in a['amr']:
        def order(f):
            xyz = [f['amr'][lvl][f'xg_{k}'][:] for k in (3, 2, 1)]
            return np.lexsort(xyz)
        ia, ib = order(a), order(b)
        for k in ('xg_1','xg_2','xg_3','son_flag'):
            np.testing.assert_array_equal(a['amr'][lvl][k][:].reshape(len(ia), -1)[ia],
                                          b['amr'][lvl][k][:].reshape(len(ib), -1)[ib])
        for group in ('gravity','hydro'):
            x, y = a[group][lvl], b[group][lvl]
            assert set(x) == set(y)
            for k in x:
                errors.setdefault(k, {})[lvl] = metric(x[k][:].reshape(-1,8)[ia], y[k][:].reshape(-1,8)[ib])
    return errors


def align(p, q, kind, saved, new=False):
    def rows(g):
        ids = stored_values(g['identity'])
        mask = g['ptypep'][:] == kind
        if kind == 2:
            assert np.all(ids[mask] == -1)
        if kind == 1:
            mask &= np.isin(ids, list(saved)) != new
        idx = np.flatnonzero(mask)
        return idx[np.argsort(ids[idx])]
    i, j = rows(p), rows(q)
    assert len(i) == len(j)
    result = dict(count=len(i))
    if not len(i):
        return result, {}
    if new or kind == 2:
        # New IDs are assigned by MPI prefix sums. Sink cloud IDs repeat.
        def points(g, sel):
            return np.column_stack([g[f'x_{k}'][:][sel] for k in (1,2,3)]) % 1.
        dist, pairs = cKDTree(points(q,j), boxsize=1).query(points(p,i), k=2)
        assert len(set(pairs[:,0])) == len(i) and (dist[:,0] < dist[:,1]).all()
        result.update(position_max=float(dist[:,0].max()), next_neighbour_min=float(dist[:,1].min()))
        j = j[pairs[:,0]]
    a, b = stored_values(p['identity'])[i], stored_values(q['identity'])[j]
    if not new:
        np.testing.assert_array_equal(a,b)
    result['changed_ids'] = int(np.count_nonzero(a != b))
    result['fields'] = {k:metric(p[k][:][i],q[k][:][j]) for k in p
                        if k not in ('npart_per_cpu','stellar_source_model_values','identity')}
    return result, {int(x):int(y) for x,y in zip(a,b)} if kind==1 else {}


def compare(model):
    q = model == 'q'
    old, start, end = (4,192,200) if q else (8,2,4)
    roots = [Path('reference'), Path('doubled')]
    report = dict(model=model, ranks=[old,old*2], start=start, end=end)
    with h5py.File(roots[0]/'output_00001/data_00001.h5','r') as first, \
         h5py.File(roots[0]/'output_00002/data_00002.h5','r') as a, \
         h5py.File(roots[1]/'output_00002/data_00002.h5','r') as b:
        saved = star_table(first['particles'])
        history_rows = []
        for name, f, n in zip(roots, (a,b), (old,old*2)):
            h = f['header'].attrs
            assert h['ncpu'].item() == n and h['nstep_coarse'].item() == end
            assert f['sinks'].attrs['nsink'].item() == (0 if q else 1)
            assert h['nvar'].item() == (19 if q else 18)
            history_rows.append(history(name,n,start,end,saved,star_table(f['particles']),q))
            report[name.name] = history_rows[-1][0]
        report['header'] = {k:metric(a['header'].attrs[k],b['header'].attrs[k]) for k in
                            ('aexp','time','nstep','nstep_coarse','dtnew','dtold','epot_tot_old','epot_tot_int')}
        report['grid'] = grids(a,b)
        assert set(a['sinks']) == set(b['sinks'])
        report['sinks'] = {k:metric(a['sinks'][k][:],b['sinks'][k][:]) for k in a['sinks']}
        p, t = a['particles'], b['particles']
        verify_source(first,a,model,STELLAR[model],old,old)
        report['source'] = verify_source(a,b,model,STELLAR[model],old,2*old)
        report['particles'] = {}
        join = {}
        for name, kind in (('cdm',0),('saved_stars',1),('new_stars',1),('clouds',2)):
            entry, ids = align(p,t,kind,saved,name=='new_stars')
            report['particles'][name] = entry
            join.update(ids)
        (_, x, birth), (_, y, birth2) = history_rows
        assert {join[i]:s for i,s in birth.items()} == birth2
        assert {(join[i],s) for i,s in x} == set(y)
        report['age_or_tick_changes'] = sum(v[:3] != y[join[i],s][:3] for (i,s),v in x.items())
        report['tick_changes'] = sum(v[2] != y[join[i],s][2] for (i,s),v in x.items())
        def decode(word):
            return struct.unpack('>d', bytes.fromhex(word))[0]
        for k, field in enumerate(('previous_indtab','next_indtab')):
            report[field] = metric([decode(v[k]) for v in x.values()],
                                   [decode(y[join[i],s][k]) for i,s in x])
            report[field]['changed'] = sum(v[k] != y[join[i],s][k] for (i,s),v in x.items())
        report['individual_returns'] = metric([v[3] for v in x.values()], [y[join[i],s][3] for i,s in x])
        report['individual_energies'] = metric([v[4] for v in x.values()], [y[join[i],s][4] for i,s in x])
        report['new_id_map'] = {i:join[i] for i in sorted(birth)}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    assert not sys.flags.optimize and sys.argv[1] in ('q','l')
    compare(sys.argv[1])
