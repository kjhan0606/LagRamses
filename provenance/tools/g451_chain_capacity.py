"""Estimate elapsed integration time and restart headroom for the original G451 pair.

This reads compact planning records only. A stress case shortens the clock
advance per step while keeping cost per step fixed, or changes the cost
while holding the integration clock fixed. It never edits the run schedule.
"""
import hashlib
import json
from math import isclose
from pathlib import Path

from g451_budget import LIMIT, interval, project
from g451_rank_epoch import FIXED_EPOCHS, step_limit

BACKGROUND = dict(omega_m=.0493017, omega_l=.9506983, omega_k=0.)
PROJECTION = 'e108b6ab7900ea919f0674d8de1ebfbcb4043ab74f87ef3518cb2bbaba4824f9'
TRANSFER = '4f376b2c7510a21cde486a18b396248b045773af6d7fd5f795a2bb89d0ba62df'


def leg(model, source, row, *, advance_factor=1., cost_factor=1., candidate=False):
    route = 'same'+str(source)
    start, end, _ = FIXED_EPOCHS[route]
    cap = step_limit(route, model) if candidate else step_limit(route)
    overhead = row['overhead_proxy_s']
    if (model not in ('l', 'q') or set(row['rates']) != {'4', '12'}
            or not all(0 < x < float('inf') for x in (advance_factor, cost_factor, overhead))):
        raise ValueError('Expected two timing samples and positive clock factors')
    rates = {n: dict(advance=r['advance']*advance_factor, step_s=r['step_s']*cost_factor)
             for n, r in row['rates'].items()}
    if not all(0 < x < float('inf') for r in rates.values() for x in r.values()):
        raise ValueError('Missing positive measured step cost or advance')
    a, b = 1./(1+start), 1./(1+end)
    parent = dict(a=a, first_s=overhead, after_endpoint_s=0.)
    projected = project([(parent, rates, BACKGROUND)], model, b, step_limit=cap)
    gap = interval(model, a, b, BACKGROUND)
    wall = 10*3600 if start == 39 else LIMIT
    samples = {}
    for n, window in projected['windows'].items():
        steps = window['steps']
        samples[n] = dict(steps=steps, hours=window['hours'], spare_steps=cap-steps,
                          spare_hours=(wall/3600)-window['hours'],
                          minimum_advance_fraction=gap/(cap*window['advance']),
                          step_cost_factor_at_limit=((wall-overhead)/((steps-1)*window['step_s'])
                                                          if steps > 1 else None))
    return dict(to_z=end, step_cap=cap, wall_hours=wall/3600,
                fits=projected['below_limits'] and projected['longest_hours'] < wall/3600,
                windows=samples)


def schedule(inputs, *, advance_factor=1., cost_factor=1., candidate=False):
    # These are adjacent in scale factor. Only the LCDM writer still has
    # to go from z39 to z29. The QUMOND checkpoint already exists.
    start = 39
    total = {n: 0. for n in ('4', '12')}
    output = []
    first_failure = None
    while start:
        models = 'l' if start == 39 else 'lq'
        rows = {m: leg(m, start, inputs[m], advance_factor=advance_factor,
                       cost_factor=cost_factor, candidate=candidate) for m in models}
        end = rows['l']['to_z']
        if end >= start:
            raise ValueError('Nondecreasing redshift')
        if first_failure is None:
            for m in models:
                if not rows[m]['fits']:
                    first_failure = dict(source=start, target=end, model=m)
                    break
        # Parents have to finish together before *either* next writer starts.
        for n in total:
            total[n] += max(r['windows'][n]['hours'] for r in rows.values())
        output.append(dict(from_z=start, to_z=end, models=rows,
                           elapsed_hours=total.copy() if first_failure is None else None))
        start = end
    return dict(candidate=candidate, advance_factor=advance_factor, cost_factor=cost_factor,
                first_controller_limit=first_failure, legs=output)


def checked(path, digest):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f'Unexpected input {path}')
    return json.loads(data)


def report(results):
    transfer = checked(results/'g451_z29_transfer_1924292/transfer.json', TRANSFER)
    projected = checked(results/'g451_z29_q_1913546/projection.json', PROJECTION)
    plan = checked(results/'g451_pair_update_1923299/forward/plan.json', projected['source_plan_sha256'])
    children = (results/'g451_pair_update_1923299/forward/children.jsonl').read_text().splitlines()
    writer, = [row for row in map(json.loads, children) if row['role'] == 'l']
    if (writer['id'] != transfer['writers']['l'] or '--time=10:00:00' not in writer['argv']
            or writer['argv'][-1] != plan['models']['l']['effective_sha256']):
        raise ValueError('Unexpected staged LCDM wall time or input')
    writers = projected['z29']
    inputs = projected['z24']
    if (transfer['jobs']['1923829'] != projected['paired_controller']
            or transfer['controller'] != projected['controller_revision']
            or transfer['writers'] != {m: writers[m]['job'] for m in 'lq'}
            or writers['l']['state'] != 'PENDING' or writers['q']['state'] != 'COMPLETED'
            or not isclose(writers['q']['checkpoint']['aexp'], 1/30, rel_tol=1.e-11)
            or [inputs[m]['basis'] for m in 'lq'] != ['previous_z39', 'saved_z29']):
        raise ValueError('Require the original G451 asynchronous restart')
    base = schedule(inputs)
    for m in 'lq':
        for n in ('4', '12'):
            new = base['legs'][1]['models'][m]['windows'][n]
            if (new['steps'] != inputs[m]['estimated_steps'][n]
                    or not isclose(new['hours'], inputs[m]['estimated_hours'][n], rel_tol=1.e-12)):
                raise ValueError('Cannot reproduce the projected z24 leg')
    for n in ('4', '12'):
        old = plan['models']['l']['resources']['full_window_estimate']['windows'][n]
        new = base['legs'][0]['models']['l']['windows'][n]
        if old['steps'] != new['steps'] or not isclose(old['hours'], new['hours'], rel_tol=1.e-12):
            raise ValueError('Cannot reproduce the staged LCDM duration')
    return dict(controller=transfer['controller'], as_of=projected['time'],
                scope='Conditional solver hours from the start of 1923828, excluding queues and analysis. '
                      'Use 10 hours for 1923828 and the 46-hour scheduling ceiling thereafter. No galaxy formation time inferred.',
                unchanged=base, shorter_steps=schedule(inputs, advance_factor=.8),
                revised_shorter_steps=schedule(inputs, advance_factor=.8, candidate=True),
                doubled_cost=schedule(inputs, cost_factor=2.))


if __name__ == '__main__':
    print(json.dumps(report(Path(__file__).resolve().parents[1]/'results'), indent=2, allow_nan=False))
