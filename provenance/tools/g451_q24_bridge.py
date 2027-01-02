"""Recover only the unscheduled QUMOND output 7 of Grammar job 1927799."""
import json
from pathlib import Path
import shutil
import sys

import h5py
import hashlib
import re

import g451_rank_epoch as epoch
from g451_population import snapshot, transition
from zoom_epoch import measure
from zoom_resume import overlap, field_overlap

ROOT = Path('/gpfs/kjhan/RAR_QUMOND/runs')
FIRST = ROOT/'g451_z29_q_1913546'
ORIGIN = ROOT/'g451_z24_q_1927799'
OLD = FIRST/'output_00006/data_00006.h5'
MID = ORIGIN/'output_00007/data_00007.h5'
END = Path('output_00008/data_00008.h5')


def read(path):
    return json.loads(Path(path).read_text())


def save(name, result):
    with Path(name).open('x') as stream:
        print(json.dumps(result, indent=2, allow_nan=False), file=stream)


def deck(text):
    old = read(ORIGIN/'policy.json')
    assert epoch.digest(ORIGIN/'effective.nml') == 'c0d1afb876e99e72681bef7e4d1bc3789c982b5cd31cebb877e7edbe95ac6e48'
    assert text == (ORIGIN/'effective.nml').read_text()
    assert old['start_step']==959 and old['route']=='same29' and old['model']=='q'
    assert old['scheduled_aout']==.04 and old['noutput']==1 and old['expected_backups']==0
    assert old['fbackup']==old['periodic_steps']==10**9 and old['tout']==1.e100
    assert old['hydro_transport']=='llf_sonic_minmod'
    # Keep the physical endpoint. Only the restart number and coarse step cap change.
    updated = epoch.replace(text,'nrestart',6,7)
    return epoch.replace(updated,'nstepmax',1471,1567)


def replay_prefix(path):
    # Slurm may interrupt a later diagnostic record. Compare only complete
    # updates through 1055 and pin the identical prefix in both jobs.
    text = path.read_text()
    marker, = re.finditer(r'(?m)^ *Fine step= +1056 [^\n]*\n', text)
    prefix = text[:marker.end()]
    assert prefix.count('Job control: extra output requested at step') == 1
    assert re.search(r'Job control: extra output requested at step +1055\s', prefix)
    return prefix


def stage():
    assert MID.resolve(strict=True)==MID and not END.exists()
    assert epoch.verify_output(FIRST,'q') == OLD
    assert (ORIGIN/'output_00006/data_00006.h5').samefile(OLD)
    assert epoch.digest(Path('ramses_final3d'))==epoch.LAYOUT['q'][1]
    assert epoch.digest(Path('zoom_hydro_runtime.sh'))==epoch.RUNTIME
    source = read(ORIGIN/'policy.json')
    text = deck((ORIGIN/'effective.nml').read_text())
    with h5py.File(MID) as f:
        h=f['header'].attrs
        assert h['ifout'].item()==8 and h['iout'].item()==1
        assert h['ncpu'].item()==64 and h['nstep_coarse'].item()==1055
        writer=epoch.check_writer(f,'q',64)
    state=measure(MID,'q',20,qumond_step=1055)
    assert all(state[k]==0 for k in ('particles','active_stars','cumulative_births','sinks'))
    assert 1/30 < state['aexp'] < .04
    before = read(FIRST/'summary.json')
    oldlog=(FIRST/'rank_0.log').read_text()
    log=replay_prefix(ORIGIN/'rank_0.log')
    save('mid_log.json',dict(sha256=hashlib.sha256(log.encode()).hexdigest()))
    initial=overlap('q',oldlog,log,OLD,stopped_at_output=True,reader_ranks=64)
    assert initial['step']==959
    audit=transition(OLD,MID,0,64,ORIGIN,before,state,parent_sink_capacity=8,sink_capacity=2000)
    assert audit['before']==source['population']['q']
    after,_=snapshot(MID,0,64,state,sink_capacity=2000)
    assert after==audit['after']
    free=shutil.disk_usage('.').free
    assert free>2*state['checkpoint_bytes']+8*1024**3
    policy=dict(source,namelist=str(Path('effective.nml').resolve()),start_step=1055,
                start_aexp=state['aexp'],input_number=7,output_number=8,route='q24step1055',
                source_record=writer,bridge_writer=1927799,nstepmax=1567,free_bytes=free,
                population={'q':after},estimated_dump_bytes=state['checkpoint_bytes'],
                bridge_digest=next(line[:64] for line in Path('bridge.sha256').read_text().splitlines()
                                   if line[64:]=='  '+str(MID)))
    policy.pop('estimated_pair_bytes',None)
    assert epoch.check_q24_bridge(Path.cwd(),policy)==state['aexp']
    with Path('effective.nml').open('x') as stream:
        stream.write(text)
    save('policy.json',policy)
    save('mid_summary.json',state)
    save('mid_overlap.json',initial)
    save('mid_population.json',audit)
    print(json.dumps(policy,indent=2))


def finish():
    mid=read('mid_summary.json')
    policy=read('policy.json')
    assert epoch.check_q24_bridge(Path.cwd(),policy)==mid['aexp']
    assert Path('effective.nml').read_text()==deck((ORIGIN/'effective.nml').read_text())
    old=replay_prefix(ORIGIN/'rank_0.log')
    assert hashlib.sha256(old.encode()).hexdigest()==read('mid_log.json')['sha256']
    log=Path('rank_0.log').read_text()
    # The original job continues through the saved update. Check both the
    # field at the output time and the replayed post-update inventories.
    comparison=overlap('q',old,log,MID,reader_ranks=64)
    with h5py.File(MID) as f:
        comparison.update(field_overlap(old,log,1055,f['header'].attrs['time'].item(),stopped=False))
    save('overlap.json',comparison)
    state=measure(END,'q',20,target=.04,qumond_step=None)
    save('summary.json',state)
    audit=transition(MID,END,0,64,Path.cwd(),mid,state,parent_sink_capacity=2000,sink_capacity=2000)
    assert audit['before']==policy['population']['q']
    save('population.json',audit)
    assert epoch.verify_output(Path.cwd(),'q')==END.resolve()


if __name__=='__main__':
    assert __debug__
    {'stage':stage,'finish':finish}[sys.argv[1]]()
