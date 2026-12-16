"""Two-step Group 480 L12 pressure and thermal audit, with Group 434 replay."""
import csv
import gzip
import json
from pathlib import Path
import sys

from g480_clock import measure
from g480_heat import summarize as ledger
from g480_hot12 import ref, levels, deck, load
from g480_thermal import history, summarize, initial_particles, initial_leaves
from g480_pfix import pressure
from g480_pressure_by_step import compare, read


def save(name, value):
    Path(name).write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')


def table(name, columns, data):
    with open(name, 'w') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(columns.split())
        out.writerows(data)


def check(test):
    reference = ref/'g434_hllc_1762380/hllc/two_step'
    expected = load(ref/'g480_hot12_1763470/plan.json')['leaves']
    config = Path('effective.nml').read_text()
    assert config == deck() == (ref/'g480_hot12_1763470/effective.nml').read_text()
    if test:
        with gzip.open(reference/'run.log.gz', 'rt') as stream:
            log = stream.read()
        header = (ref/'lcdm_g434_stellar_start_1752802/clock/header.bin').read_bytes()
        n = 75559226
    else:
        log = Path('run.log').read_text()
        with open('ic8/ic_deltab', 'rb') as stream:
            header = stream.read(56)
        reader = load('reader.json')
        assert reader['leaves'] == expected
        n = reader['particles']
        assert n == sum(expected.values()) == 110480476
    report = history(log, None, 2, allow_l13=True, finest=12, expected_particles=n)
    leaves = initial_leaves(log, levels)
    assert sum(leaves.values()) == n
    initial_particles(log, n)
    if test:
        assert json.loads(json.dumps(report)) == load(reference/'audit.json')
        # Artificial zero pressure change for every archived Group 434 thermal call.
        assert 'RAR_PRESSURE_V1' not in log
        for c in report['thermal']['calls']:
            log += (f"\nRAR_PRESSURE_V1 {c['step']} {c['level']} {c['time_code']} "
                    f"{c['leaf_updates']} 0 0 0 0 0 0 1 1 1\n")
    else:
        assert {str(i): v for i,v in leaves.items()} == expected
        density = summarize(log, expected_redshift=99, levels=levels)
        assert density['status']=='detailed' and density['total_leaf_added_mass_msun']==0
        report['initial_density'] = density
    clock = measure(header, config, log, report, 12, 2)
    save('clock.json', clock)
    save('audit.json', report)
    table('ledger.csv', 'case step level calls updates code_volume_seconds heating_erg cooling_erg net_rhs_erg accepted_erg difference_erg difference_over_gross',
          ledger('regression' if test else 'target', report, clock['intervals']))
    totals = pressure(log, report['thermal']['calls'])
    rows = compare(read('pressure.csv'),read('ledger.csv'),steps=2,highest=13)
    table('steps.csv', 'step level updates changed fraction added_erg removed_erg net_over_thermal gross_over_thermal gross_over_abs_before', rows)
    if test:
        assert all(r[3]==0 and r[-2]==0 for r in rows)
    save('summary.json', dict(synthetic_pressure=test,particles=n,updates=totals[0][2],
        changed=totals[0][3],redshifts=[s['redshift'] for s in report['steps']],
        proper_Myr=clock['solver_Myr'],relative_clock=clock['relative_total'],
        drift_from_first_census=report['steps'][-1]['relative_drift']))


if __name__=='__main__':
    assert sys.argv[1] in ('test','run')
    check(sys.argv[1]=='test')
