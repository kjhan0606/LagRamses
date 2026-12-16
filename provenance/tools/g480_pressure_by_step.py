"""Check pressure work against the independent uninstrumented thermal ledger."""
import csv
from collections import defaultdict
from math import fsum, isclose, isfinite
from pathlib import Path
import sys


def read(name):
    with Path(name).open() as stream:
        return list(csv.DictReader(stream))


def thermal(row):
    return float(row['heating_erg']) + float(row['cooling_erg'])


def compare(rows, ledger, *, steps=12, highest=12):
    bins = defaultdict(list)
    for row in rows:
        step, level = int(row['step']), int(row['level'])
        assert 0 <= step < steps and 8 <= level <= highest
        assert 0 <= int(row['changed']) <= int(row['leaves'])
        assert int(row['nonpositive_after']) == 0
        for label in [str(level), 'all'] + (['refined'] if level > 8 else []):
            bins[step, label].append(row)
    assert {k for k, label in bins if label == 'all'} == set(range(steps))
    result = []
    for item in ledger:
        key = int(item['step']), item['level']
        group = bins.pop(key)
        assert len(group) == int(item['calls'])
        updates = sum(int(r['leaves']) for r in group)
        assert updates == int(item['updates']) > 0
        changed = sum(int(r['changed']) for r in group)
        added, removed, scale, gross = [
            fsum(float(r[k]) for r in group)
            for k in ('added_erg', 'removed_erg', 'abs_before_erg', 'gross_thermal_erg')]
        assert all(isfinite(v) and v >= 0 for v in (added, removed, scale, gross))
        assert isclose(gross, thermal(item), rel_tol=2e-12) and min(scale, gross) > 0
        result.append((*key, updates, changed, changed/updates, added, removed,
                       (added-removed)/gross, (added+removed)/gross, (added+removed)/scale))
    assert not bins
    return result


def regression(ledger):
    rows = []
    for r in ledger:
        if r['level'].isdigit():
            n = int(r['calls'])
            m, remainder = divmod(int(r['updates']), n)
            g = thermal(r)/n
            for i in range(n):
                rows.append(dict(step=r['step'], level=r['level'], leaves=m+(i<remainder),
                                 changed=2, nonpositive_after=0, added_erg=g, removed_erg=g,
                                 abs_before_erg=4*g, gross_thermal_erg=g))
    result = compare(rows, ledger)
    assert all(net == 0 and gross == 2 and scale == .5 for *_, net, gross, scale in result)
    for damaged in (rows[:-1], rows + rows[:1], [dict(rows[0], gross_thermal_erg=0)] + rows[1:]):
        try:
            compare(damaged, ledger)
        except AssertionError:
            continue
        raise ValueError('damaged comparison passed')
    print('Verified cancellation and missing, repeated and corrupted input rejection', len(result))


if __name__ == '__main__':
    reference = read('reference.csv')
    regression(reference)
    if sys.argv[1] == 'run':
        data = compare(read('pressure.csv'), reference)
        with open('steps.csv', 'w') as stream:
            writer = csv.writer(stream, lineterminator='\n')
            writer.writerow('step level updates changed fraction added_erg removed_erg net_over_thermal gross_over_thermal gross_over_abs_before'.split())
            writer.writerows(data)
        for level in ['all', 'refined', '8', '9', '10', '11', '12']:
            print('peak gross/thermal', max((r for r in data if r[1] == level), key=lambda r:r[-2]))
    else:
        assert sys.argv[1] == 'test'
