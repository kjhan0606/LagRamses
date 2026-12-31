"""Verify the G451 native 16-to-64 rank restart and the new z=39 output."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from check_qumond_cosmo_step import records
from g451_rank_epoch import edit_hydro_transport, verify_template
from g451_writer import check as check_writer
from zoom_epoch import measure
from zoom_rank_replay import wide_sum
from zoom_resume import check_layout, field_overlap, prepare


PARENT = Path('/gpfs/kjhan/RAR_QUMOND/runs/g451_step621_q_1804835')
EPOCH = 1 / 40
RANKS = 64


def read(path):
    return json.loads(Path(path).read_text())


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')


def preflight(transport='hllc_minmod'):
    checkpoint = PARENT/'output_00004/data_00004.h5'
    parent = read(PARENT/'summary.json')
    assert parent['step'] == 621 and not any(parent[key] for key in
        ('particles', 'active_stars', 'cumulative_births', 'sinks', 'nonzero_particle_epochs'))
    assert (checkpoint.parent/'COMPLETE').read_text().strip()=='00004'
    assert checkpoint.stat().st_size==parent['checkpoint_bytes']
    with h5py.File(checkpoint, 'r') as f:
        writer = check_writer(f, 'q', 16)
        h = f['header'].attrs
        np.testing.assert_allclose(h['aexp'].item(), parent['aexp'], rtol=1.e-12, atol=0.)
        assert h['nstep_coarse'].item()==h['qumond_source_generation'].item()==parent['step']
        assert h['qumond_force_enabled'].item()==1 and h['qumond_source_mode'].item()==127
        assert f['particles'].attrs['npart_total'].item()==f['sinks'].attrs['nsink'].item()==0
    policy = prepare('q', PARENT, None, 4, EPOCH)
    deck = Path('effective.nml')
    text = edit_hydro_transport(deck.read_text(), transport)
    verify_template(text, 'q', transport)
    deck.write_text(text)
    policy.update(route='recover64', model='q', redshift=39, nstepmax=1133,
                  input_number=4, output_number=5, preserve_hilbert=False,
                  source_record=writer, writer_ranks=16, reader_ranks=RANKS,
                  hydro_transport=transport)
    save('policy.json', policy)
    print(json.dumps(policy), flush=True)


def verify_restart():
    saved = PARENT/'output_00004/data_00004.h5'
    policy = read('policy.json')
    transport = policy.get('hydro_transport', 'hllc_minmod')
    verify_template(Path('effective.nml').read_text(), 'q', transport)
    text = Path('rank_0.log').read_text()
    original = (PARENT/'rank_0.log').read_text()
    for field in ('AMR', 'hydro', 'poisson', 'particle'):
        assert f'HDF5 {field} restore done.' in text
    for marker in ('STELLAR_SOURCE_RESTART_IDENTITY_PASS', 'FFTW3 CPU direct Poisson solver enabled',
                   'RAR_QUMOND_FFT_PRECOND_V1', 'Run completed'):
        assert marker in text
    check_layout('q', text, 16, RANKS, 0)
    with h5py.File(saved, 'r') as f:
        h = f['header'].attrs
        step, time, proper = [h[key].item() for key in
                              ('nstep_coarse', 'time', 'qumond_proper_time')]
        source = dict(model='q', step=step, saved_aexp=h['aexp'].item(),
                      writer_ranks=16, reader_ranks=RANKS)
    assert step==policy['start_step']==621
    np.testing.assert_allclose(records(text, 'RAR_QUMOND_RESTART_CLOCK_V1', 3),
                               [[step,time,proper]], rtol=1.e-13, atol=1.e-12)
    source.update(field_overlap(original,text,step,time,stopped=False))

    # Reuse the independently summed leaf integrals from the earlier 64-rank
    # run. Signed net momentum is sensitive to order in the MPI reduction.
    trial = read('history64.json')
    assert trial['ranks']==RANKS and trial['steps']==list(range(step,step+4))
    fields = records(text, 'RAR_QUMOND_PUBLICATION_V1', 10)
    reference = np.array(trial['fields'])
    start = fields[:len(reference)]
    # The restored field precedes any update by the chosen hydro solver.
    np.testing.assert_allclose(start[0, :3], reference[0, :3], rtol=0., atol=1.e-11)
    np.testing.assert_allclose(start[0, 9], reference[0, 9], rtol=1.e-7, atol=1.e-25)
    clock = records(text, 'RAR_QUMOND_EVOLVE_END_V1', 5)
    np.testing.assert_array_equal(clock[:4, 0], trial['steps'])
    assert np.all(np.diff(clock[:, 2]) > 0)
    integrals = np.array([wide_sum(Path.cwd(), RANKS, n) for n in trial['steps']])
    trial_integrals = np.array(trial['wide'], float)
    if transport == 'hllc_minmod':
        np.testing.assert_array_equal(start[:, [0, 2]], reference[:, [0, 2]])
        np.testing.assert_allclose(start[:, 1], reference[:, 1], rtol=0., atol=1.e-11)
        np.testing.assert_allclose(start[:, 9], reference[:, 9], rtol=1.e-7, atol=1.e-25)
        np.testing.assert_allclose(clock[:4], trial['clocks'], rtol=1.e-10, atol=1.e-13)
        np.testing.assert_allclose(integrals, trial_integrals, rtol=1.e-7, atol=1.e-25)
    else:
        assert 'MUSCL: minmod with sound speed velocity slope limit' in text
        # The altered flux can redistribute gas and change the force after
        # the restart. The initial mass must still match in the cold phase.
        np.testing.assert_allclose(integrals[:, 0], trial_integrals[:, 0], rtol=1.e-10, atol=0.)
        assert np.any(clock[:, 0] >= 648)
    assert np.max(abs(fields[:,5:7]))<=1.e-9 and np.max(abs(fields[:,7]))<=1.e-12
    source.update(verified_updates=trial['steps'], hydro_transport=transport,
                  max_first_force_change=float(np.max(abs(start[:,9]/reference[:,9]-1.))),
                  max_residual=float(np.max(abs(fields[:,5:7]))))
    save('overlap.json',source)

    output = Path('output_00005/data_00005.h5')
    state = measure(output,'q',20,EPOCH,qumond_step=None)
    assert policy['start_step'] < state['step'] <= policy['nstepmax']
    assert state['leaves']>=256**3
    with h5py.File(output,'r') as f:
        writer = check_writer(f,'q',RANKS)
    assert writer['step']==state['step']
    assert writer['source_sha256']==policy['source_record']['source_sha256']
    save('summary.json', state)
    save('writer.json',writer)
    print(json.dumps(state), flush=True)


if __name__=='__main__':
    assert __debug__
    command, *options = sys.argv[1:]
    if command == 'prepare':
        preflight(*options)
    else:
        assert command == 'verify' and not options
        verify_restart()
