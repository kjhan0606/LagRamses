"""Forecast synchronized G451 outputs from independently advancing LLF restarts."""
from datetime import datetime, timedelta
import json
import math
from pathlib import Path
import sys

from g451_budget import LIMIT, interval
from g451_l12_restart_status import JOBS
from g451_rank_epoch import FIXED_EPOCHS, step_limit

BACKGROUND = dict(omega_m=.0493017, omega_l=.9506983, omega_k=0.)


def future(rate, model, z):
    route = 'same'+str(z)
    source, target, _ = FIXED_EPOCHS[route]
    gap = interval(model, 1/(source+1), 1/(target+1), BACKGROUND)
    steps = math.ceil(gap/rate['clock_per_update'])
    wall = steps*rate['seconds_per_update']
    return dict(from_z=z, to_z=target, steps=steps, solver_hours=wall/3600,
                margin_to_step_limit=step_limit(route, model)-steps,
                margin_to_wall_ceiling_hours=(LIMIT-wall)/3600)


def schedule(report, window, *, delay_hours=0.):
    """Apply a delay at each synchronization, never to the independent QUMOND leg."""
    now = datetime.fromisoformat(report['as_of'])
    if now.utcoffset() != timedelta(hours=9) or not math.isfinite(delay_hours) or delay_hours < 0:
        raise ValueError('Require KST and nonnegative scheduling delays')
    rates, endpoints = {}, {}
    for model,(job, name, z, *layout, digest) in JOBS.items():
        run = report[model]
        if (run['state'] != 'RUNNING' or run['job'] != job or run['target_z'] != z
                or run['phase'] != 'evolving' or run['deck_sha256'] != digest):
            raise ValueError('Expected the two original LLF integrations in flight')
        rate = rates[model] = run['windows'][str(window)]
        if not all(math.isfinite(rate[k]) and rate[k] > 0 for k in ('clock_per_update','seconds_per_update')):
            raise ValueError('Missing positive measured advance or cost')
        if rate['step_margin'] < 0 or rate['minimum_wall_margin_s'] <= 0:
            raise ValueError('Current step or time budget insufficient')
        endpoints[model] = [datetime.fromisoformat(x) for x in rate['projected_epoch_kst']]
        if len(endpoints[model]) != 2 or not now <= endpoints[model][0] <= endpoints[model][1]:
            raise ValueError('Invalid timing bracket')

    # The z=39 QUMOND snapshot already exists. Its z=29 leg runs independently.
    legs = {'l39_29':future(rates['l'],'l',39),
            'l29_24':future(rates['l'],'l',29), 'q29_24':future(rates['q'],'q',29)}
    if any(x['margin_to_step_limit'] < 0 or x['margin_to_wall_ceiling_hours'] <= 0 for x in legs.values()):
        raise ValueError('A shorter future interval is needed before projecting paired arrival')
    arrivals = []
    for lcdm39, qumond29 in zip(endpoints['l'], endpoints['q'], strict=True):
        lcdm29 = lcdm39+timedelta(hours=delay_hours+legs['l39_29']['solver_hours'])
        common29 = max(lcdm29, qumond29)
        at24 = {m: common29+timedelta(hours=delay_hours+legs[m+'29_24']['solver_hours']) for m in 'lq'}
        times = dict(l39=lcdm39, q29=qumond29, l29=lcdm29, both29=common29,
                     l24=at24['l'], q24=at24['q'], both24=max(at24.values()))
        arrivals.append({k:v.isoformat(timespec='seconds') for k,v in times.items()})
    return dict(delay_per_restart_h=delay_hours, integrations=legs, projected_kst=arrivals)


def predict(report):
    return {str(n):[schedule(report,n,delay_hours=d) for d in (0,1)] for n in (4,12)}


if __name__ == '__main__':
    print(json.dumps(predict(json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
