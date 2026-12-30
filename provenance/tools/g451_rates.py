"""Measure G451 wall time and rank cost over the same three complete gas updates."""
import csv
from datetime import datetime, timedelta
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np

from g451_scale import read, unpack, write
from zoom_checkpoint_outlook import CLOCK

RUNS = Path('/gpfs/kjhan/RAR_QUMOND/runs')


def live(bill):
    root = RUNS/'g451_step621_l_1804836'
    target = read(root/'policy.json')['scheduled_aout']
    partner = read(root/'partner.json')
    assert target == partner['aexp'] and partner['step'] == 621
    assert int(bill['AllocCPUS']) == 8
    raw = (root/'rank_0.log').read_bytes()
    rows = []
    offset = 0
    for stamp in CLOCK.finditer(raw):
        block = raw[offset:stamp.start()]
        hits = re.findall(rb'RAR_GLOBAL_INVENTORY_V1\s*after_cooling\s+(\d+)\s+(\S+)',block)
        if not hits:
            # Final scheduled stop has no following gas update.
            assert rows and np.isclose(rows[-1][1],target,atol=0,rtol=1e-11)
            break
        (step,a), = hits
        assert int(step)==572+len(rows)
        if rows:
            assert float(a)>rows[-1][1] and float(stamp[1])>rows[-1][2]
        rows.append((int(step),float(a),float(stamp[1])))
        offset = stamp.end()
    assert len(rows)>=14
    k, a, total = rows[-1]
    report = dict(last_update=k, scale_factor=a, redshift=1/a-1, elapsed_clock_s=total,
                  prefix_bytes=offset, prefix_sha256=hashlib.sha256(raw[:offset]).hexdigest(),
                  target=target, target_redshift=1/target-1, state=bill['State'], windows={})
    if bill['State'] != 'RUNNING' or a >= target*(1-1e-11):
        if bill['State']=='COMPLETED':
            assert (root/'COMPLETE').is_file() and np.isclose(a,target,rtol=1e-11,atol=0)
        return report
    history = read('budget.json')['models']['l']['segments']
    # Use the larger of the two measured output and termination costs.
    tail = max(row['after_endpoint_s'] for row in history)
    started = datetime.fromisoformat(bill['Start'])
    elapsed = int(bill['ElapsedRaw'])
    for n in (4,12,len(rows)-1):
        _, prior_a, prior_clock = rows[-n-1]
        rate = np.log(a/prior_a)/n
        per_step = (total-prior_clock)/n
        left = int(np.ceil(np.log(target/a)/rate))
        next_steps = int(np.ceil(np.log(.025/target)/rate))
        # An in-progress update is already part of Slurm elapsed time.
        end = total + left*per_step + tail
        report['windows'][str(n)] = dict(mean_step_s=per_step, mean_delta_ln_a=rate,
            remaining_updates=left, remaining_h=(end-elapsed)/3600, output_tail_s=tail,
            estimated_end_kst=(started+timedelta(seconds=end)).isoformat(timespec='seconds'),
            next_z39_updates=next_steps,
            next_z39_compute_h=(rows[0][2]+(next_steps-1)*per_step+tail)/3600)
    return report


def result(model, job, n, bill, final):
    d = Path(str(job))
    layout = read(d/'layout.json')
    assert layout['model']==model and layout['ranks']==n
    base = read(d/'baseline.json')
    baseline = read(model+'_measured.json')
    assert {k:v for k,v in base.items() if k!='cost'}==baseline
    # Recompute the comparison from the staged original-rank measurements.
    row = dict(job=job, ranks=n, slurm=bill['State'], accepted=False)
    if not final:
        return base, row
    assert bill['State'] not in ('RUNNING','PENDING','COMPLETING','CONFIGURING')
    root = d/'run'
    if not (root/'rank_0.log').is_file() or 'Run completed' not in (root/'rank_0.log').read_text():
        assert bill['State']!='COMPLETED'
        row['reason']='no completed four-step integration'
        return base, row
    try:
        measured = unpack((root/'rank_0.log').read_text(),layout,False)
    except (ValueError,AssertionError,IndexError) as err:
        if bill['State']=='COMPLETED':
            raise
        row['reason']='incomplete diagnostics: '+repr(err)[:160]
        return base, row
    row['cost']=measured['cost']
    row['mean_seconds']=measured['mean_excluding_first']
    row['startup_speedup']=base['elapsed_through_fourth']/measured['elapsed_through_fourth']
    row['rate_ratio']=measured['cost']['ln_a_per_hour']/base['cost']['ln_a_per_hour']
    row['parallel_efficiency']=row['rate_ratio']*base['ranks']/n
    row['core_hours_ratio']=measured['cost']['core_hours']/base['cost']['core_hours']
    row['four_step_wall_saved_s']=base['elapsed_through_fourth']-measured['elapsed_through_fourth']
    if (root/'comparison.json').is_file():
        comparison = read(root/'comparison.json')
        row['inventory_violations']=comparison['inventory_violations']
        row['momentum_error_over_energy_scale']=comparison['peak_momentum_error_over_energy_scale']
    if bill['State']=='COMPLETED':
        assert bill['ExitCode']=='0:0' and (root/'COMPLETE').read_text().strip()==f'G451_SCALE_VERIFIED_{model}_{n}'
        assert int(bill['AllocCPUS'])==n and not (root/'FAILED').exists()
        assert not row['inventory_violations'] and read(root/'overlap.json')['model']==model
        np.testing.assert_allclose(row['rate_ratio'],comparison['speedup_excluding_first'],rtol=1e-7,atol=0)
        row['accepted']=True
    return base, row


def main(final):
    with open('slurm.psv') as f:
        accounting={r['JobID']:r for r in csv.DictReader(f,delimiter='|')}
    summary=dict(mode='terminal' if final else 'reference',measurements={})
    for model, jobs in [('l',[(1896315,32),(1896551,128)]), ('q',[(1895771,64),(1896552,128)])]:
        observations=[]
        for job, ranks in jobs:
            b,row=result(model,job,ranks,accounting[str(job)],final)
            observations.append(row)
        candidates=[r for r in observations if r['accepted'] and r['rate_ratio']>1.]
        summary['measurements'][model]=dict(reference_ranks=b['ranks'],reference_cost=b['cost'],
             reference_mean_s=b['mean_excluding_first'],trials=observations,
             fastest_passing_ranks=max(candidates,key=lambda r:r['rate_ratio'])['ranks'] if candidates else b['ranks'])
    if not final:
        summary['lcdm_progress']=live(accounting['1804836'])
    write('rates.json',summary)


if __name__=='__main__':
    assert sys.argv[1] in ('reference','terminal')
    main(sys.argv[1]=='terminal')
