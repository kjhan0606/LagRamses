"""Replay the four G451 LCDM updates and inject faults into private log copies."""
from contextlib import redirect_stdout, chdir
from io import StringIO
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

from g451_scale import compare, read, unpack, write
from zoom_resume import overlap


def perturb(text, phase, column, delta):
    key = 'RAR_GLOBAL_INVENTORY_V1' + phase
    left, right = text.split(key, 1)
    items = list(re.finditer(r'\S+', right))
    assert int(items[0].group()) == 572 and int(items[2].group()) == 18
    token = items[column]
    return left + key + right[:token.start()] + str(float(token.group()) + delta) + right[token.end():]


def replay(text):
    private = Path.cwd()
    with TemporaryDirectory(dir=private) as d, chdir(d):
        for name in ('layout.json','baseline.json','reference.txt'):
            Path(name).symlink_to(private/name)
        Path('rank_0.log').write_text(text)
        with redirect_stdout(StringIO()):
            compare()


def main():
    assert not sys.flags.optimize
    log = Path('rank_0.log').read_text()
    # This run predates the cost field. Rebuild it from the identical log prefix.
    base = unpack(Path('reference.txt').read_text(),read('layout.json'),True)
    assert {k:v for k,v in base.items() if k!='cost'} == read('archived_baseline.json')
    write('baseline.json',base)
    with redirect_stdout(StringIO()):
        compare()
    current = read('comparison.json')
    old = read('original.json')
    assert current['inventory_violations'] == []
    assert [v['column'] for v in old['inventory_violations']] == [29]*4
    assert current['particle_list_visits']['delta'] == [6049,6049,6059,6070]
    for k in ('speedup_excluding_first','baseline','trial','max_relative_gas_error',
              'max_relative_energy_error','max_relative_tagged_error'):
        assert current[k] == old[k]
    checked = overlap('l',Path('prior.log').read_text(),log,Path('checkpoint.h5'))
    replay(log)
    failures = []
    for case, args in {
        'one CDM particle missing': ('before_agn',22,-1),
        'live duplicate': ('after_agn',29,1),
        'invalid link': ('after_cooling',30,1),
        'list changed during cooling': ('before_cooling',29,1),
        'different gas mass': ('after_cooling',3,0.001),
        'different gas momentum': ('after_cooling',4,1.e-11),
        'different gas energy': ('after_cooling',7,1.e-10),
        'different live CDM mass': ('before_agn',23,1.e-4),
        'missing live marker': None
    }.items():
        if args is None:
            changed = log.replace('RAR_MERGED_AGN_INVENTORY_V1','MISSING_RECEIPT',1)
        else:
            changed = perturb(log,*args)
        assert changed != log
        try:
            replay(changed)
        except AssertionError:
            failures.append(case)
        else:
            raise AssertionError(f'Accepted {case}')
    print(json.dumps(dict(original_slurm_job=1896315, original_slurm_state='FAILED',
                         overlap=checked, rejected=failures, changed_production=False),indent=2))


if __name__ == '__main__':
    main()
