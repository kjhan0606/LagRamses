"""Use the matched G451 four-step QUMOND measurements to predict the cost to z=39."""
import csv
from datetime import datetime, timedelta
import math
import sys

import numpy as np

from g451_rates import live
from g451_scale import read, write


def trial(ranks, job, bills, clock, cells, count):
    data = read(f'history{ranks}.json')
    meta = read(f'summary{ranks}.json')
    bill, mpi = bills[job], bills[job+'.0']
    assert data['ranks'] == ranks and data['steps'] == list(range(621,625))
    assert all(v['State']=='COMPLETED' and v['ExitCode']=='0:0' for v in (bill,mpi))
    assert int(bill['AllocCPUS']) == int(mpi['NTasks']) == ranks
    assert meta['step'] == cells['step'] == 625 and meta['model'] == 'q'
    assert meta['leaves'] == cells['acceleration']['all']['cells']
    assert meta['tagged_leaves'] == cells['acceleration']['zoom']['cells']
    np.testing.assert_allclose(meta['aexp'], clock['scale_factors'][-1], rtol=1.e-11, atol=0)
    times = np.array(data['clocks'])
    np.testing.assert_allclose(times[:,1],clock['recorded'][:-1],rtol=0,atol=1.e-10)
    np.testing.assert_allclose(times[:,2],clock['recorded'][1:],rtol=0,atol=1.e-10)
    np.testing.assert_allclose(times[:,3],clock['measured_increments'],rtol=0,atol=1.e-12)
    assert mpi['MaxRSS'].endswith('K') and bill['ReqMem'].endswith('K')
    rss = int(mpi['MaxRSS'][:-1])/1024**2
    mem = int(bill['ReqMem'][:-1])/1024**2/ranks
    assert 0 < rss <= mem
    elapsed = int(bill['ElapsedRaw'])
    wait = (datetime.fromisoformat(bill['Start'])-datetime.fromisoformat(bill['Submit'])).total_seconds()
    steady = data['seconds'][1:]
    mean = sum(steady)/len(steady)
    np.testing.assert_allclose(data['mean_after_first_s'], mean)
    fixed = elapsed-sum(steady)
    assert fixed >= data['seconds'][0] > 0 and len(steady) == 3 and wait>=0
    hours = (fixed+(count-1)*mean)/3600
    return dict(job=job, ranks=ranks, placement=bill['NodeList'], peak_rank_gib=rss,
                requested_per_rank_gib=mem, wait_s=wait, elapsed_s=elapsed,
                seconds=data['seconds'], mean_after_first_s=mean, fixed_s=fixed,
                hours=hours, core_hours=ranks*hours,
                observed_step_range_h=[(fixed+(count-1)*v)/3600 for v in (min(steady),max(steady))])


def main():
    with open('slurm.psv') as stream:
        bills = {row['JobID']:row for row in csv.DictReader(stream,delimiter='|')}
    clock = read('reconstruction.json')
    prev = read('estimate.json')['qumond']
    cells = read('cells.json')
    compared = read('history.json')
    n = math.ceil((clock['target_time']-clock['recorded'][0])/clock['measured_increments'][0])
    assert n == prev['steps'] and prev['target_redshift'] == 39
    assert cells['max_field_scaled'] <= 1.e-7
    for kind in ('acceleration','velocity'):
        for region in ('all','zoom'):
            m = cells[kind][region]
            assert m['max_scaled'] <= 1.e-7 and m['relative_l2'] <= 1.e-7
    small, large = (trial(r,j,bills,clock,cells,n) for r,j in [(16,'1897269'),(64,'1897270')])
    np.testing.assert_allclose(large['hours'],prev['hours'])
    speed = small['mean_after_first_s']/large['mean_after_first_s']
    np.testing.assert_allclose(speed, compared['rate_ratio'], rtol=1.e-9)
    lcdm = live(bills['1804836'])
    pairs = {}
    # The actual pending continuations still request 8 and 16 ranks.
    for width, row in lcdm['windows'].items():
        start = datetime.fromisoformat(row['estimated_end_kst'])
        item = dict(lcdm8_hours=row['next_z39_compute_h'])
        for t in (small,large):
            hours = max(t['hours'],row['next_z39_compute_h'])
            item[f'with_q{t["ranks"]}'] = dict(pair_hours=hours,
                      earliest_no_queue_kst=(start+timedelta(hours=hours)).isoformat(timespec='seconds'))
        pairs[width]=item
    result = dict(start_z=prev['start_redshift'], end_z=39, updates=n, trial16=small, trial64=large,
                  step_speedup=speed, interval_speedup=small['hours']/large['hours'],
                  interval_core_hour_ratio=large['core_hours']/small['core_hours'],
                  extra_wait_break_even_h=small['hours']-large['hours'],
                  fixed_update_cost_assumed=True, queue_delay_in_forecast=False, lcdm=lcdm,
                  conditional_pair=pairs, pending_states={k:bills[k]['State'] for k in ('1804893','1804895')})
    write('forecast.json',result)


if __name__ == '__main__':
    assert not sys.flags.optimize
    main()
