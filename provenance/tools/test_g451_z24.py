"""Exercise both live G451 dependency routes without submitting or evolving any gas."""
from copy import deepcopy
import json
from pathlib import Path
import tempfile

import h5py

import g451_z24 as z


def refuse(func, *args):
    try:
        func(*args)
    except (ValueError, AssertionError, FileExistsError):
        return
    raise AssertionError('accepted invalid input: '+func.__name__)


def route(owner, temp):
    original = z.previous.TOOLS
    z.previous.TOOLS = z.ANALYSIS/f'g451_next_{owner}'/'tools'
    before = dict(models=dict(l=dict(ranks=8, GiB_per_rank=16), q=dict(ranks=16, GiB_per_rank=20)))
    if owner == z.WINDOW:
        before['models']['mid'] = before['models']['q']
    root = temp/owner
    it = iter(str(i) for i in range(11, 20))
    try:
        ids = z.previous.dispatch(before, z.PINS[owner], owner, root, lambda _: next(it))
    finally:
        z.previous.TOOLS = original
    ledger = [json.loads(s) for s in (root/'children.jsonl').read_text().splitlines()]
    graph = z.identify(owner, before, ledger)
    assert ids == graph['jobs'] and graph['q_number'] == (7 if owner == z.WINDOW else 6)
    for key in ('argv', 'id', 'namelist'):
        bad = deepcopy(ledger)
        bad[0][key] = bad[1][key]
        refuse(z.identify, owner, before, bad)
    refuse(z.identify, owner, before, ledger[:-1])
    rev = '0'*40
    arm = root/'arm'
    z.dispatch('20', rev, graph, arm, lambda _: '21')
    cmd = z.read(arm/'children.jsonl')['argv']
    expect = '--dependency=afterok:20:'+':'.join(ids[k] for k in ('l', 'q', 'kin'))
    assert expect in cmd and cmd[-2:] == ['plan', '20']
    assert not any('g451_resume.sbatch' in s for s in cmd)
    plan = dict(models={m:dict(effective_sha256=key*64) for m, key in [('l', 'a'), ('q', 'b')]})
    actions = []
    numbers = iter(['22', '23', '24'])

    def capture(argv):
        actions.append(argv)
        return next(numbers)

    after = z.dispatch('21', rev, graph, root/'plan', capture, plan)
    assert after == dict(l='23', q='22', kin='24')
    for cmd, m, other in zip(actions[:2], 'ql', 'lq', strict=True):
        assert '--dependency=afterok:21' in cmd and '--time=46:00:00' in cmd
        assert '--ntasks='+('32' if m == 'l' else '64') in cmd
        assert '--mem-per-cpu='+('8G' if m == 'l' else '6G') in cmd
        assert cmd[-7:] == [rev, 'g451', '--from-z29', ids[m], m, ids[other],
                            plan['models'][m]['effective_sha256']]
    assert '--dependency=afterok:21:23:22' in actions[2]
    assert actions[2][-9:] == [rev, 'z24', ids['kin'], z.PINS[owner], '23', '22',
                                ids['l'], ids['q'], '00007' if owner == z.WINDOW else '00006']
    refuse(z.dispatch, '21', rev, graph, root/'plan', capture, plan)
    refuse(z.dispatch, '21', rev, graph, root/'duplicate', lambda _: '22', plan)
    return dict(verified=True, models='32 LCDM, 64 QUMOND', QUMOND_parent=graph['q_number'])


def historical(m, path, number, job, table):
    actual = z.read(path/'summary.json')
    baseline = z.read(Path(m+'_baseline.json'))
    cells = z.read(Path(m+'_cells.json'))
    assert cells['step'] == baseline['step'] == actual['step']+4
    assert sum(row['leaves'] for row in cells['levels'].values()) == baseline['leaves']
    with h5py.File(path/f'output_{number:05d}'/f'data_{number:05d}.h5', 'r') as f:
        assert f['sinks'].attrs['nindsink'].item() == 0
        assert f['header'].attrs['ncpu'].item() == z.LAYOUT[m][2]
    peak = z.memory(table, m, job, actual, baseline)
    if m == 'q':
        assert 4 < peak['earlier_peak_GiB'] <= peak['estimated_rank_GiB']
        assert 1.25*peak['estimated_rank_GiB'] < peak['allocated_rank_GiB'] == 6
        interrupted = deepcopy(table)
        interrupted['1895771.0']['State'] = 'CANCELLED'
        refuse(z.memory, interrupted, m, job, actual, baseline)
    refuse(z.memory, table, m, job, dict(actual, leaves=actual['leaves']*5), baseline)
    bad = deepcopy(table)
    bad[job+'.0']['MaxRSS'] = ''
    refuse(z.memory, bad, m, job, actual, baseline)
    record, windows, head = z.series(path, m, number, table[job])
    # Mock only the epoch here. Measured rates refer to the earlier epoch.
    example = dict(record, a=1/30)
    target = z.forecast([(example, windows, head)], m, 1.)
    refuse(z.forecast, [(example, windows, head)], m, 100.)
    refuse(z.forecast, [(record, windows, head)], m, 1.)
    state = dict(actual, step=1000, aexp=1/30)
    observed = dict(step=1000, aexp=1/30, active_stars=0, sinks=0, births=0)
    z.ready(state, observed, m)
    for key in observed:
        refuse(z.ready, state, dict(observed, **{key:1}), m)
    return dict(measurement=record, sampled_memory=peak, example_at_z29_only=target)


def checks():
    with tempfile.TemporaryDirectory(dir='.') as d:
        root = Path(d)
        routes = [route(pin, root) for pin in z.PINS]
        z.no_duplicate('20', '20 rar-g451-z24-arm', root)
        refuse(z.no_duplicate, '20', '21 rar-g451-z24-plan', root)
        refuse(z.no_duplicate, '20', '21 g451_resume.sbatch rev g451 --from-z29 11 l 12', root)
        (root/'g451_z24_l_23').mkdir()
        refuse(z.no_duplicate, '20', '', root)
    table = z.accounting(['1804770', '1804835'])
    measured = {}
    for m, stage, num, job in (('l', 'extend', 3, '1804770'), ('q', 'step621', 4, '1804835')):
        path = z.RUNS/f'g451_{stage}_{m}_{job}'
        measured[m] = historical(m, path, num, job, table)
    z.save('checks.json', dict(simulated_submission=True, hydro_launched=False, routes=routes,
                               earlier_measurements=measured))


if __name__ == '__main__':
    checks()
