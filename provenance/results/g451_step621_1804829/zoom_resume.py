"""Restart a matched redshift-99 zoom and check the overlap with its parent run."""
import json
from pathlib import Path
import re
import shutil
import sys

import h5py
import numpy as np
from check_qumond_cosmo_step import records


Q_STEPS = (0, 160, 320, 480, 621)


def prepare(model, parent, partner, restart=1):
    info = json.loads((parent / 'summary.json').read_text())
    step = info['step']
    assert info['model'] == model and step > 0
    if not 1 <= restart < len(Q_STEPS)-1:
        raise ValueError("Unexpected restart output number")
    q_end = Q_STEPS[restart+1]
    snapshot = parent / f'output_{restart:05}/data_{restart:05}.h5'
    assert snapshot.stat().st_size == info['checkpoint_bytes']
    text = (parent / 'effective.nml').read_text()
    target = 1.1
    changes = {'nrestart': (str(restart-1), str(restart))}
    if model == 'q':
        assert step == Q_STEPS[restart]
        changes.update(nstepmax=(str(step+1),str(q_end+1)), foutput=(str(step),str(q_end)))
    else:
        q = json.loads(partner.read_text())
        target = q['aexp']
        assert q['model'] == 'q' and q['step'] == q_end and info['aexp'] < target < 1
        previous_start = 0 if restart==1 else json.loads((parent/'policy.json').read_text())['start_step']
        assert 0 <= previous_start < step < previous_start+512
        changes['nstepmax'] = str(previous_start+512), str(step+512)
        # The saved LCDM epoch can differ by a few ulps from its requested aout.
        requested, = re.findall(r'(?m)^\s*aout=(\S+)$', text)
        np.testing.assert_allclose(float(requested), info['aexp'], rtol=1e-11, atol=0)
        changes['aout'] = requested, format(target,'.17g')
    for key,(old,new) in changes.items():
        text,n = re.subn(rf'(?m)^([ \t]*{key}=){re.escape(old)}$', rf'\g<1>{new}',text)
        assert n == 1, key
    if restart==1:
        assert not re.search(r'(?im)^\s*informat\s*=',text)
        text,n = re.subn(r"(?m)^([ \t]*outformat='hdf5')$", r'\1\n informat="hdf5"', text)
        assert n == 1
    else:
        assert re.findall(r'(?im)^\s*informat\s*=(.*)$',text)==['"hdf5"']
    settings = {line.strip() for line in text.splitlines()}
    assert {'noutput=1','tout=1.0d100','fbackup=1000000000','levelmax=20','rar_birth_level=20',
            'hydro=.true.','metal=.true.','cooling=.true.','agn=.true.',
            'dust_mass_enabled=.false.',"radiation_transport='none'"} <= settings
    assert (f'foutput={q_end}' if model=='q' else 'match_aout=.true.') in settings
    if model=='l':
        assert 'foutput=1000000000' in settings
    else:
        assert 'aout=1.1' in settings
    if restart == 3:
        required = {'cosmo=.true.', 'poisson=.true.', 'use_fftw=.true.',
                    'abort_on_mg_nonconvergence=.true.', 'rt=.false.', 'sink=.true.',
                    'eps_star=0.01', 'haardt_madau=.true.', 'sink_AGN=.true.',
                    'use_mond=.true.' if model == 'q' else 'use_mond=.false.'}
        assert required <= settings, required - settings
        assert "feedback_mode='channel_resolved'" in text and 'use_snii=.true.' in text
    deck=Path('effective.nml')
    free=shutil.disk_usage('.').free
    assert free > 2*snapshot.stat().st_size + 4*1024**3
    deck.write_text(text)
    return dict(namelist=str(deck.resolve()),start_step=step,start_aexp=info['aexp'],
                noutput=1,scheduled_aout=target,periodic_steps=q_end if model=='q' else 10**9,
                expected_new_dumps=1,expected_backups=0,estimated_dump_bytes=info['checkpoint_bytes'],
                free_bytes=free)


def overlap(model, oldlog, newlog, path):
    markers=['HDF5: streaming restore with saved Hilbert ownership','STELLAR_SOURCE_RESTART_IDENTITY_PASS']
    markers.extend(f'HDF5 {field} restore done.' for field in ('AMR','hydro','poisson','particle'))
    assert all(marker in newlog for marker in markers)
    with h5py.File(path) as f:
        attrs=f['header'].attrs
        step=attrs['nstep_coarse'].item()
        epoch=attrs['aexp'].item()
        if model=='q':
            clock=records(newlog,'RAR_QUMOND_RESTART_CLOCK_V1',3)
            np.testing.assert_allclose(clock, [[step,attrs['time'].item(),attrs['qumond_proper_time'].item()]],rtol=1e-13,atol=1e-12)
    phase,width=('before_native_return',34) if model=='q' else ('before_agn',33)
    rows=[]
    for log in (oldlog,newlog):
        stream = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',log)
        all_rows=records(stream,'RAR_GLOBAL_INVENTORY_V1'+phase,width)
        row,=all_rows[all_rows[:,0]==step]
        rows.append(row)
    a,b=rows
    np.testing.assert_allclose(a,b,rtol=1.e-7,atol=1.e-25)
    # The native QUMOND source runs after the gas step. LCDM records before AGN.
    if model=='l':
        np.testing.assert_allclose(b[1],epoch,rtol=1e-11,atol=0)
    slot=19 if model=='q' else 18
    assert a[2]==b[2]==slot and a[3]>0 and a[slot+2]>0
    return dict(model=model,step=step,saved_aexp=epoch,inventory_aexp=b[1],
                relative_gas_mass_change=b[3]/a[3]-1,
                relative_tagged_mass_change=b[slot+2]/a[slot+2]-1)


if __name__=='__main__':
    mode,model,base,*extra=sys.argv[1:]
    parent=Path(base)
    restarts = {'prepare': 1, 'extend': 2, 'step621': 3}
    if mode in restarts:
        result=prepare(model,parent,Path(extra[0]) if extra else None, restarts[mode])
    elif mode=='compare':
        result=overlap(model,(parent/'rank_0.log').read_text(),Path('rank_0.log').read_text(),Path(extra[0]))
    else:
        raise ValueError(mode)
    print(json.dumps(result,indent=2,allow_nan=False))
