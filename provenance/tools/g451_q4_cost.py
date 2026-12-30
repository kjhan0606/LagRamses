"""Estimate G451 time to z=39 at 64 QUMOND ranks, conditional on unchanged cost."""
import csv
import math
from pathlib import Path
import subprocess

import h5py
import numpy as np

from g451_budget import interval
from g451_rates import live
from g451_scale import read, write


def main():
    assert (Path('mode.txt').read_text().strip() == 'single64')
    q = read('history64.json')
    start, end = (read(name+'.json') for name in ('original', 'summary'))
    assert q['steps'] == list(range(621, 625)) and q['ranks'] == 64
    assert start['step'] == 621 and end['step'] == 625
    assert start['model'] == end['model'] == 'q'
    np.testing.assert_allclose(q['cost']['a_end'], end['aexp'], rtol=1.e-11, atol=0)
    with open('slurm.psv') as stream:
        bills = {r['JobID']: r for r in csv.DictReader(stream, delimiter='|')}
    job = bills['1897270']
    assert job['State'] == 'COMPLETED' and job['AllocCPUS'] == '64'
    assert bills['1804893']['AllocCPUS'] in ('0','16')
    measured = int(job['ElapsedRaw'])
    head = dict(tuple(s.strip() for s in line.split('=', 1)) for line in
                Path('info.txt').read_text().splitlines() if '=' in line)
    assert int(head['nstep_coarse']) == 625 and int(head['ncpu']) == 64
    a = [start['aexp']] + [r[1] for r in q['native']['after_native_birth']]
    with h5py.File('trial/output_00005/data_00005.h5', 'r') as f:
        attrs = f['header'].attrs
        parameters = [float(attrs[k].item()) for k in ('omega_m', 'omega_l', 'omega_k', 'aexp_ini')]
        saved_time = attrs['time'].item()
        saved_proper = attrs['qumond_proper_time'].item()
    with open('clock.txt', 'w') as stream:
        subprocess.run(['./clock'], input=' '.join(map(str, parameters))+'\n', text=True, stdout=stream, check=True)
    table = np.loadtxt('clock.txt')[::-1]
    assert table.shape == (1001, 3) and np.all(np.diff(table, axis=0) > 0)
    assert table[0, 0] < a[0] < a[-1] < .025 < table[-1, 0]
    epoch = np.interp(a, table[:, 0], table[:, 1])
    target = np.interp(.025, table[:, 0], table[:, 1])
    clocks = np.array(q['clocks'])
    actual = np.r_[clocks[0, 1], clocks[:, 2]]
    np.testing.assert_allclose(epoch, actual, rtol=0, atol=1.e-10)
    np.testing.assert_allclose(epoch[-1], saved_time, rtol=0, atol=1.e-10)
    np.testing.assert_allclose(np.interp(saved_time, table[:, 1], table[:, 2]), saved_proper, rtol=0, atol=1.e-12)
    np.testing.assert_allclose(np.diff(epoch), .0425, rtol=0, atol=1.e-10)
    continuous = np.array([interval('q', x, y, head) for x, y in zip(a, a[1:])])
    steps = (target-epoch[0])/np.mean(clocks[:, 3])
    write('reconstruction.json', dict(parameters=parameters, scale_factors=a, recorded=actual.tolist(),
          reconstructed=epoch.tolist(), max_clock_error=max(abs(epoch-actual)),
          measured_increments=clocks[:, 3].tolist(), continuous_increments=continuous.tolist(),
          max_relative_change_continuous=max(abs(continuous/clocks[:, 3]-1)), target_time=target))
    num = math.ceil(steps)
    fixed = measured-sum(q['seconds'][1:])
    assert fixed >= q['seconds'][0] and 4 < num <= 512
    hours = (fixed+(num-1)*q['mean_after_first_s'])/3600.
    old = read('budget.json')['models']['q']['forecasts']['z39']
    assert old['target_a'] == .025 and all(v['steps'] == num for v in old['windows'].values())
    result = dict(job=1897270, ranks=64, mean_step_s=q['mean_after_first_s'],
                  measured_wall_s=measured, first_step_plus_overhead_s=fixed,
                  start_redshift=start['redshift'], trial_end_redshift=end['redshift'],
                  target_redshift=39, steps_continuous=steps, steps=num, hours=hours,
                  core_hours=64*hours, largest_historical_slowdown=old['previous_max_ratio'],
                  historical_slowdown_hours=old['previous_max_ratio']*hours,
                  original_16_rank_forecast_h=old['longest_hours'],
                  original_16_rank_forecast_core_hours=16*old['longest_hours'],
                  matched_16_rank_trial_status=bills['1897269']['State'],
                  unchanged_z39_allocation=bills['1804893']['State'],
                  conditional_on_stable_cost=True, queue_time_included=False)
    write('estimate.json', dict(qumond=result, lcdm=live(bills['1804836'])))


if __name__ == '__main__':
    main()
