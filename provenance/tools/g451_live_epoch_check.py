"""Compare stopping at a scheduled output with continuing past the same output."""
from pathlib import Path
import json
import math
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g451_live_header import counts
from g451_live_audit import worst
from g451_qbh_pair import clouds
from g451_repack import STELLAR, stored_values, verify_source
from g451_stellar_ranks import align, grids, metric, records, star_table
from zoom_resume import check_layout, overlap

EPOCHS = {'l': (.026, .027), 'q': (.020311, .020317), 'b': (.02012, .02024)}
EQUAL = np.testing.assert_array_equal
CLOSE = np.testing.assert_allclose


def path(folder):
    return folder / ('data_' + folder.name[-5:] + '.h5')


def inventory(f):
    p = f['particles']
    ids = stored_values(p['identity'])
    tags = p['ptypep'][:]
    m = p['mass'][:]
    assert (m > 0).all()
    ns = f['sinks'].attrs['nsink'].item()
    bh = f['sinks/msink'][:] if ns else np.array([])
    cloud = [math.fsum(m[(tags == 2) & (ids == -i)]) for i in range(1, ns+1)]
    EQUAL(np.count_nonzero(tags == 2), ns*2109)
    CLOSE(cloud, bh, rtol=1.e-11, atol=0.)
    return dict(dm_mass=math.fsum(m[tags == 0]), star_mass=math.fsum(m[tags == 1]),
                bh_mass=bh.tolist(), cloud_mass=cloud)


def compare(x, y, base, model, n, writer, a, sinks):
    """Sort AMR octs and particles independently of storage order."""
    left, right = counts(x), counts(y)
    assert left == right and left['match'] and left['ranks'] == n
    assert left['hdf5']['sinks'] == sinks and left['hdf5']['stars'] > 0
    assert left['hdf5']['dm'] == (960 if model == 'l' else 0)
    report = dict(counts=left, target=a)
    with h5py.File(path(x)) as f, h5py.File(path(y)) as g:
        report['aexp'] = [z['header'].attrs['aexp'].item() for z in (f, g)]
        CLOSE(report['aexp'], a, rtol=1.e-11, atol=0)
        for z in (f, g):
            h = z['header'].attrs
            assert h['nvar'].item() == (18 if model == 'l' else 19)
            if model == 'q':
                assert h['qumond_source_generation'].item() == left['step']
            report['source'] = verify_source(base, z, model, STELLAR[model], writer, n)
        report['header'] = {k:metric(f['header'].attrs[k], g['header'].attrs[k])
                            for k in ('time','aexp','nstep','nstep_coarse','dtnew','dtold')}
        report['inventory'] = [inventory(z) for z in (f, g)]
        report['grid'] = grids(f, g)
        assert set(f['sinks']) == set(g['sinks'])
        report['sinks'] = {k:metric(f['sinks'][k][:], g['sinks'][k][:]) for k in f['sinks']}
        p, q = f['particles'], g['particles']
        saved = star_table(p)
        EQUAL(sorted(saved), sorted(star_table(q)))
        report['dm'], _ = align(p, q, 0, saved)
        report['stars'], _ = align(p, q, 1, saved)
        if sinks == 1:
            report['clouds'], _ = align(p, q, 2, saved)
        if sinks == 2:
            report['clouds'] = clouds(p, q)
    return report


def sources(arms, n, model):
    """Account for gas deposition over identical portions of the trajectory."""
    logs = [(folder / f'rank_{i}.log').read_text() for folder in arms for i in range(n)]
    def rows(tag, size):
        return np.array([r for text in logs for r in records(text, tag, size)]).reshape(-1, size)
    commits = rows('RAR_STELLAR_COMMIT_V1', 28 if model == 'l' else 29)
    elements = rows('RAR_STELLAR_ELEMENT_V1', 9).reshape(-1, 11, 9)
    EQUAL(len(elements), len(commits))
    assert len(commits)
    CLOSE(commits[:, 6], commits[:, 10], rtol=1.e-8, atol=1.e-18)
    EQUAL(elements[:, :, :5], np.repeat(commits[:, None, :5], 11, axis=1))
    CLOSE(elements[:, :, 7], elements[:, :, 8], rtol=1.e-8, atol=1.e-25)
    CLOSE(elements[:, :, 8], commits[:, 16:27], rtol=1.e-12, atol=1.e-25)
    agn = rows('RAR_AGN_LOCATION_V1', 23)
    requested, deposited = map(math.fsum, agn[:, [16, 22]].T)
    CLOSE(requested, deposited, rtol=1.e-8, atol=1.e-24)
    pop = rows('RAR_POPIII_V1', 12)
    values = dict(commits=len(commits), population_III_events=len(pop),
                  popIII_energy_erg=math.fsum(pop[:, 9]), popIII_returned_msun=math.fsum(pop[:, 8]),
                  total_returned_msun=math.fsum(commits[:, 10]*commits[:, 7]),
                  elements_code_mass=list(map(math.fsum, commits[:, 16:27].T)),
                  agn_requested=requested, agn_deposited=deposited)
    if model == 'q':
        fields = rows('RAR_QUMOND_PUBLICATION_V1', 10)
        residual = float(np.max(abs(fields[:, 5:7])))
        assert residual <= 1.e-9 and np.max(abs(fields[:, 7])) <= 1.e-12
        values['max_poisson_residual'] = residual
    return values


def analyse(root, case):
    model = 'l' if case == 'l' else 'q'
    n = 16 if model == 'l' else 4
    writer = 8 if model == 'l' else 4
    sinks = {'l': 1, 'q': 0, 'b': 2}[case]
    num = 1 if case == 'b' else 2
    mid, end = f'output_{num:05d}', f'output_{num+1:05d}'
    through, cut, resume = (root / case / name for name in ('through', 'cut', 'resume'))
    assert (resume / mid).samefile(cut / mid)
    initial = through / 'output_00001'
    data = dict(model=model, writer=writer, reader=n)
    def log(folder):
        return (folder / 'rank_0.log').read_text()
    with h5py.File(path(initial)) as base:
        if case != 'b':
            for folder in (through, cut):
                check_layout(model, log(folder), writer, n, base['particles'].attrs['npart_total'].item())
        for name, other, number, a in zip(('mid','end'), (cut, resume), (mid, end), EPOCHS[case]):
            data[name] = compare(through/number, other/number, base, model, n, writer, a, sinks)
    assert data['mid']['counts']['step'] < data['end']['counts']['step']
    data['overlap'] = overlap(model, log(cut), log(resume), path(cut/mid),
                              stopped_at_output=True, reader_ranks=n)
    full = sources([through], n, model)
    split = sources([cut, resume], n, model)
    data['full'], data['split'] = full, split
    data['difference'] = {key:metric(full[key], split[key]) for key in full}
    return data


def digest(values):
    def state(key):
        part = values[key]
        g = part['grid']
        return dict(step=part['counts']['step'], aexp=part['aexp'], counts=part['counts']['hdf5'],
                    density=worst({'uold_1': g['uold_1']}, 'uold_'), gas=worst(g, 'uold_'),
                    acceleration=worst(g, 'f_'), potential=worst(g, 'phi'),
                    stars=part['stars']['fields']['mass'], sink_mass=part['sinks'].get('msink'),
                    stellar_writer=part['source'].get('new_mpi'), time=part['header']['time'])
    return dict(mid=state('mid'), end=state('end'), overlap=values['overlap'],
                full=values['full'], split=values['split'], difference=values['difference'])


if __name__ == '__main__':
    assert not sys.flags.optimize
    summary = {}
    for case in EPOCHS:
        values = analyse(Path(sys.argv[1]), case)
        Path(case+'.json').write_text(json.dumps(values, allow_nan=False, indent=2) + '\n')
        summary[case] = digest(values)
        print(case, values['end']['counts']['hdf5'], values['overlap'], flush=True)
    Path('summary.json').write_text(json.dumps(summary, allow_nan=False, indent=2) + '\n')
