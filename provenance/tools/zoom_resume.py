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


def prepare(model, parent, partner, restart=1, target_epoch=None):
    info = json.loads((parent / 'summary.json').read_text())
    step = info['step']
    assert info['model'] == model and step > 0
    if target_epoch is None:
        if not 1 <= restart < len(Q_STEPS)-1:
            raise ValueError("Unexpected restart output number")
        q_end = Q_STEPS[restart+1]
    elif restart not in (4, 5, 6) or not info["aexp"] < target_epoch < 1:
        raise ValueError("Invalid fixed-epoch continuation")
    snapshot = parent / f'output_{restart:05}/data_{restart:05}.h5'
    assert snapshot.stat().st_size == info['checkpoint_bytes']
    text = (parent / 'effective.nml').read_text()
    target = 1.1 if target_epoch is None else target_epoch
    periodic = 10**9
    changes = {'nrestart': (str(restart-1), str(restart))}
    if restart in (5, 6):
        # Both models start at z=39. Only QUMOND may stop once more at z=34.
        start = 1/40 if restart == 5 else 1/35
        if (restart == 6 and model != 'q') or (
            target_epoch != 1/30 and not (model == 'q' and restart == 5 and target_epoch == 1/35)
        ):
            raise ValueError("Unsupported intermediate output")
        np.testing.assert_allclose(info['aexp'], start, rtol=1e-11, atol=0)
        if model == 'l':
            q = json.loads(partner.read_text())
            assert q['model'] == 'q' and q['step'] > Q_STEPS[4]
            np.testing.assert_allclose(q['aexp'], info['aexp'], rtol=1e-11, atol=0)
        last = json.loads((parent/'policy.json').read_text())
        previous_start = last['start_step']
        assert previous_start < step <= previous_start + 512
        if restart == 6:
            assert previous_start > Q_STEPS[4]
            np.testing.assert_allclose(last["start_aexp"], 1/40, rtol=1.e-11, atol=0)
            assert last["expected_new_dumps"] == 1 and last["expected_backups"] == 0
            assert last["periodic_steps"] == 10**9
        elif model == 'q':
            assert previous_start == Q_STEPS[4]
        assert last['noutput'] == 1 and last['scheduled_aout'] == start
        changes['nstepmax'] = str(previous_start+512), str(step+512)
        changes['aout'] = format(start,'.17g'), format(target,'.17g')
    elif model == 'q':
        assert step == Q_STEPS[restart]
        if target_epoch is None:
            periodic = q_end
            limit = q_end + 1
        else:
            limit = step + 512
            assert not re.search(r'(?im)^\s*match_aout\s*=', text)
            changes['aout'] = '1.1', format(target,'.17g') + '\n match_aout=.true.'
        changes.update(nstepmax=(str(step+1),str(limit)), foutput=(str(step),str(periodic)))
    else:
        q = json.loads(partner.read_text())
        if target_epoch is None:
            target = q['aexp']
            assert q['model'] == 'q' and q['step'] == q_end and info['aexp'] < target < 1
        else:
            assert q['model'] == 'q' and q['step'] == Q_STEPS[restart]
            np.testing.assert_allclose(q['aexp'], info['aexp'], rtol=1e-11, atol=0)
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
    for key in ('aout', 'tout', 'noutput', 'foutput', 'fbackup'):
        assert len(re.findall(rf'(?im)^\s*{key}\s*=', text)) == 1, key
    settings = {line.strip() for line in text.splitlines()}
    assert {'noutput=1','tout=1.0d100','fbackup=1000000000','levelmax=20','rar_birth_level=20',
            'hydro=.true.','metal=.true.','cooling=.true.','agn=.true.',
            'dust_mass_enabled=.false.',"radiation_transport='none'"} <= settings
    assert f'foutput={periodic}' in settings
    if periodic == 10**9:
        assert 'match_aout=.true.' in settings and f'aout={target:.17g}' in settings
    else:
        assert 'aout=1.1' in settings
    if restart >= 3:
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
                noutput=1,scheduled_aout=target,periodic_steps=periodic,
                expected_new_dumps=1,expected_backups=0,estimated_dump_bytes=info['checkpoint_bytes'],
                free_bytes=free)


def check_layout(model, log, writer, reader, particles):
    """Tie a requested rank change to the actual HDF5 writer and the rebuilt domains."""
    saved = 'HDF5: streaming restore with saved Hilbert ownership'
    tags = re.findall(r'RAR_(LCDM|QUMOND)_REPARTITION_V1\s+(\d+)\s+(\d+)', log)
    assert writer > 0 and reader > 0 and model in ('q', 'l')
    if reader == writer:
        assert log.count(saved) == 1 and not tags and 'VARIABLE NCPU' not in log
        return
    expected = 'QUMOND' if model == 'q' else 'LCDM'
    assert tags == [(expected, str(writer), str(reader))] and saved not in log
    for key, count in (('File', writer), ('New', reader)):
        assert re.findall(rf'{key}\s+ncpu\s*=\s*(\d+)\s+ordering\s*=\s*(\w+)', log) == [(str(count), 'hilbert')]
    np.testing.assert_array_equal(records(log, 'HDF5: grid-balanced Hilbert bound_key rebuilt for ncpu=', 1),
                                  [[reader]])
    assert 'Forcing load_balance after variable-ncpu restart' in log
    assert 'Variable-ncpu restart block done, entering time step' in log
    if particles:
        assert 'Particle redistribution done.' in log


def field_overlap(oldlog, newlog, step, time, *, stopped):
    # A periodic dump can have additional publications *after* the checkpoint.
    fields = records(oldlog, "RAR_QUMOND_PUBLICATION_V1", 10)
    before = fields[-1] if stopped else fields[fields[:, 0] == step-1][-1]
    after = records(newlog, "RAR_QUMOND_PUBLICATION_V1", 10)[0]
    assert before[0] == step - 1 and after[0] == step
    np.testing.assert_allclose([before[1], after[1]], time, rtol=1e-13, atol=1e-12)
    assert before[2] == after[2] > 0
    for row in (before, after):
        assert np.isfinite(row).all() and np.max(np.abs(row[5:7])) <= 1e-9
    np.testing.assert_allclose(after[-1], before[-1], rtol=1e-7, atol=1e-25)
    return dict(leaves=int(after[2]), rms_force_before=before[-1], rms_force_restored=after[-1])


def overlap(model, oldlog, newlog, path, *, stopped_at_output=False, reader_ranks=None,
            wide_reference=None):
    """Check the replayed update, or the gravity solve at a scheduled stop."""
    markers=['STELLAR_SOURCE_RESTART_IDENTITY_PASS']
    markers.extend(f'HDF5 {field} restore done.' for field in ('AMR','hydro','poisson','particle'))
    assert all(marker in newlog for marker in markers)
    with h5py.File(path) as f:
        attrs=f['header'].attrs
        step=attrs['nstep_coarse'].item()
        epoch=attrs['aexp'].item()
        writer = attrs['ncpu'].item()
        reader = writer if reader_ranks is None else reader_ranks
        count = f['particles'].attrs['npart_total'].item() if reader != writer else 0
        check_layout(model, newlog, writer, reader, count)
        result = dict(model=model, step=step, saved_aexp=epoch)
        if reader_ranks is not None:
            result.update(writer_ranks=writer, reader_ranks=reader)
        if wide_reference is not None:
            assert model == 'q' and writer != reader and not stopped_at_output
            assert count == 0 and f['sinks'].attrs['nsink'].item() == 0
        if model=='q':
            clock=records(newlog,'RAR_QUMOND_RESTART_CLOCK_V1',3)
            np.testing.assert_allclose(clock, [[step,attrs['time'].item(),attrs['qumond_proper_time'].item()]],rtol=1e-13,atol=1e-12)
            if stopped_at_output or reader != writer:
                assert attrs["qumond_source_generation"].item() == step
                result.update(field_overlap(oldlog, newlog, step, attrs['time'].item(), stopped=stopped_at_output))
                if stopped_at_output:
                    # At the final aout the solver exits before the next gas update.
                    return result
    phase,width=('before_native_return',34) if model=='q' else ('before_agn',33)
    rows=[]
    for log in (oldlog,newlog):
        stream = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',log)
        all_rows=records(stream,'RAR_GLOBAL_INVENTORY_V1'+phase,width)
        row,=all_rows[all_rows[:,0]==step]
        rows.append(row)
    a,b=rows
    if wide_reference is None:
        np.testing.assert_allclose(a,b,rtol=1.e-7,atol=1.e-25)
    else:
        from zoom_rank_replay import compare_replay
        reference = Path(wide_reference)
        # The ordinary sums on the original layout must still pass against the parent.
        overlap('q', oldlog, (reference/'rank_0.log').read_text(), path, reader_ranks=writer)
        result['replay'] = compare_replay(reference, Path.cwd(), path, writer, reader, step, a, b)
    # The native QUMOND source runs after the gas step. LCDM records before AGN.
    if model=='l':
        np.testing.assert_allclose(b[1],epoch,rtol=1e-11,atol=0)
    slot=19 if model=='q' else 18
    assert a[2]==b[2]==slot and a[3]>0 and a[slot+2]>0
    result.update(inventory_aexp=b[1],
                relative_gas_mass_change=b[3]/a[3]-1,
                relative_tagged_mass_change=b[slot+2]/a[slot+2]-1)
    return result


if __name__=='__main__':
    mode,model,base,*extra=sys.argv[1:]
    parent=Path(base)
    restarts = {'prepare': 1, 'extend': 2, 'step621': 3}
    if mode in restarts:
        result=prepare(model,parent,Path(extra[0]) if extra else None, restarts[mode])
    elif mode=='z39':
        result = prepare(model, parent, Path(extra[0]) if extra else None, 4, 1/40)
    elif mode=='z29':
        result = prepare(model, parent, Path(extra[0]) if extra else None, 5, 1/30)
    elif mode in ('z34', 'z29_after_z34'):
        if model != 'q' or extra:
            raise ValueError('Only the QUMOND branch can use the intermediate checkpoint')
        result = prepare(model, parent, None, 5, 1/35) if mode=='z34' else prepare(model, parent, None, 6, 1/30)
    elif mode=='compare':
        import argparse
        parser = argparse.ArgumentParser()
        parser.add_argument('checkpoint', type=Path)
        parser.add_argument('--reader-ranks', type=int)
        parser.add_argument('--wide-reference', type=Path)
        args = parser.parse_args(extra)
        if sys.flags.optimize:
            raise RuntimeError("Restart checks require assertions")
        if args.reader_ranks is not None:
            assert args.reader_ranks > 0
            assert set(Path.cwd().glob('rank_*.log')) == {Path.cwd()/f'rank_{r}.log' for r in range(args.reader_ranks)}
        # Initial epochs use policy.txt, later ones policy.json. Read the executed deck.
        deck = (parent / 'effective.nml').read_text()
        requested, = re.findall(r'(?m)^\s*aout=(\S+)$', deck)
        result = overlap(model, (parent/'rank_0.log').read_text(), Path('rank_0.log').read_text(),
                         args.checkpoint, stopped_at_output=model=='q' and float(requested) <= 1,
                         reader_ranks=args.reader_ranks, wide_reference=args.wide_reference)
    else:
        raise ValueError(mode)
    print(json.dumps(result,indent=2,allow_nan=False))
