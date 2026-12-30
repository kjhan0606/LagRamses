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
from g434_sink_tree_summary import read_files, summarize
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
    if model == 'l':
        # dump_all precedes AGN_feedback in amr_step. The final feedback call
        # runs after the file is closed and is outside each saved interval.
        chosen = []
        for folder in arms:
            target = float((folder/'effective.nml').read_text().split('\n aout=')[1].splitlines()[0].split(',')[-1])
            events = [r for i in range(n) for r in records((folder/f'rank_{i}.log').read_text(),
                                                          'RAR_AGN_LOCATION_V1', 23)]
            assert any(math.isclose(r[2], target, rel_tol=1.e-11) for r in events)
            chosen.extend(r for r in events if r[2] < target*(1-1.e-11))
        agn = np.asarray(chosen).reshape(-1, 23)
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


def audit_list(root, pair, step, n):
    """Compare the old all-level count with the merged lists and tree receipts."""
    def read(folder, merged):
        log = (folder/'rank_0.log').read_text()
        assert ('RAR_MERGED_AGN_INVENTORY_V1' in log) == merged
        rows = records(log, 'RAR_GLOBAL_INVENTORY_V1before_agn', 33)
        row, = [r for r in rows if r[0] == step]
        return np.array(row)
    legacy, live = {}, {}
    for arm in ('cut', 'resume'):
        old, new = root/arm, pair/arm
        assert (old/'effective.nml').read_bytes() == (new/'effective.nml').read_bytes()
        def options(folder):
            lines = (folder/'runtime.txt').read_text().replace(str(folder.parent), 'CASE').splitlines()
            return {line for line in lines if line.startswith(('RAR_', 'PHASE0_'))}
        assert options(old) | {'RAR_MERGED_AGN_INVENTORY=1'} == options(new)
        legacy[arm] = read(old, False)
        live[arm] = read(new, True)
        CLOSE(legacy[arm][:22], live[arm][:22], rtol=1.e-7, atol=1.e-25)
        EQUAL(live[arm][[22,24,26,29,30,31,32]], [960,95,2109,0,0,0,1])
        CLOSE(live[arm][27], live[arm][28], rtol=1.e-11)
    unexpected = np.flatnonzero(~np.isclose(legacy['cut'], legacy['resume'], rtol=1.e-7, atol=1.e-25))
    EQUAL(unexpected, [22,23,24,25,26,27,29])
    tree = {}
    for source, folder in (('legacy',root), ('merged',pair)):
        rows, errors = summarize(read_files(folder/'resume', n), n)
        assert not errors, errors[:2]
        for stage in ('before','after'):
            entry = rows[1, stage]
            assert entry['categories'] == dict(cdm=960, star=95, sink_cloud=2109)
            tree[source+'_'+stage] = entry
    return dict(legacy={k:v.tolist() for k,v in legacy.items()}, merged={k:v.tolist() for k,v in live.items()},
                legacy_failed_columns=unexpected.tolist(), tree=tree)


def analyse(root, case, pair):
    model = 'l' if case == 'l' else 'q'
    n = 16 if model == 'l' else 4
    writer = 8 if model == 'l' else 4
    sinks = {'l': 1, 'q': 0, 'b': 2}[case]
    num = 1 if case == 'b' else 2
    mid, end = f'output_{num:05d}', f'output_{num+1:05d}'
    through, cut, resume = (root / case / name for name in ('through', 'cut', 'resume'))
    if case == 'l':
        cut, resume = pair/'l'/'cut', pair/'l'/'resume'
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
            if case == 'l':
                data['legacy_'+name] = compare(root/case/other.name/number, other/number, base, model, n,
                                               writer, a, sinks)
    assert data['mid']['counts']['step'] < data['end']['counts']['step']
    data['overlap'] = overlap(model, log(cut), log(resume), path(cut/mid),
                              stopped_at_output=True, reader_ranks=n)
    if case == 'l':
        data['inventory_comparison'] = audit_list(root/case, pair/case, data['mid']['counts']['step'], n)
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
        values = analyse(Path(sys.argv[1]), case, Path(sys.argv[2]))
        Path(case+'.json').write_text(json.dumps(values, allow_nan=False, indent=2) + '\n')
        summary[case] = digest(values)
        print(case, values['end']['counts']['hdf5'], values['overlap'], flush=True)
    Path('summary.json').write_text(json.dumps(summary, allow_nan=False, indent=2) + '\n')
