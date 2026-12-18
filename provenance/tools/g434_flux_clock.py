"""Compare the same gas with endpoint and integrated cooling intervals."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from check_qumond_cosmo_step import check_case, H0, OMEGA, read_epoch
from check_qumond_three_steps import trend, inner
from qumond_thermal_clock import durations


def proper(a0, n, dt):
    # Integrate Friedmann equations independently at fixed supercomoving time.
    om, ol = map(lambda x: float(np.float32(x)), (OMEGA, 1-OMEGA))
    def rhs(t, y):
        a = y[0]
        return [a**3*np.sqrt(om/a**3+(1-om-ol)/a**2+ol), a*a]
    sol = solve_ivp(rhs, (0., n*dt), [a0, 0.], t_eval=np.linspace(0., n*dt, n+1),
                    rtol=1e-12, atol=1e-18)
    assert sol.success
    return np.diff(sol.y[1])*3.08e24/(1e5*float(np.float32(H0)))


def audit(path, n, dt):
    epochs = [read_epoch(path/f'composite_epoch_{i:05d}_leaf.tsv') for i in range(n+1)]
    a = np.array([e[0] for e in epochs])
    ref = proper(a[0], n, dt)
    seconds, clock = durations((path/'run.log').read_text(), epochs[0][3][:,1],
                               np.array([e[1] for e in epochs[1:]]), np.full(n,dt), a,
                               float(np.float32(H0)),ref/(365.25*86400*1e9))
    info, states, end = check_case(path,n,dt,True,True,integrated_seconds=seconds)
    clock.update(integral_bias_fixed_tau=seconds.sum()/ref.sum()-1,
                 endpoint_bias_fixed_tau=sum(clock['endpoint_seconds'])/ref.sum()-1,
                 integral_bias_fixed_a=seconds.sum()/(sum(info['stellar_clock']['frw_interval_gyr'])*365.25*86400*1e9)-1)
    return clock, states, end


if __name__ == "__main__":
    prior, refined = map(Path, sys.argv[1:])
    series = {k:[] for k in ('endpoint','integral')}
    report = {}
    for n in (2,4,8,16,32):
        dt = .04/n
        key = str(n)
        row = report[key] = {}
        for seq in series.values():
            seq.append({})
        for model in ('newtonian','qumond'):
            old = prior/'1'/(model+('_half' if n == 4 else '')) if n<=4 else refined/key/model
            new = Path(key)/model
            assert (old/'effective.nml').read_bytes() == (new/'effective.nml').read_bytes()
            info, before, eo = check_case(old,n,dt,True,True)
            clock, after, ei = audit(new,n,dt)
            np.testing.assert_array_equal(before[0],after[0])
            if n == 2 and model == 'newtonian':
                baseline = before[0][:,:8]
                w = baseline[:,5]**3
            np.testing.assert_array_equal(after[0][:,:8], baseline)
            for b,a in zip(before,after):
                np.testing.assert_array_equal(b[:,:6],a[:,:6])
            if model == 'newtonian':
                row['clock'] = clock
            else:
                assert row['clock'] == clock
            for k,end in [('endpoint',eo),('integral',ei)]:
                series[k][-1][model] = end['internal_energy']
            shift = ei['internal_energy']-eo['internal_energy']
            row[model+'_shift'] = np.sqrt(inner(w,shift,shift))
        for kind,seq in series.items():
            last = seq[-1]
            last['gap'] = last['qumond']-last['newtonian']
            stats = row[kind] = dict(gap_norm=np.sqrt(inner(w,last['gap'],last['gap'])))
            if len(seq)>1:
                for field in last:
                    delta = last[field]-seq[-2][field]
                    stats[field+'_change'] = np.sqrt(inner(w,delta,delta))
                stats['relative_change'] = stats['gap_change']/stats['gap_norm']
            if len(seq)>2:
                stats['trends'] = {field:trend(w,*(s[field] for s in seq[-3:])) for field in last}
    print(json.dumps(report, indent=2, allow_nan=False))
