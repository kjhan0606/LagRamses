"""Stage and verify G451 native restarts from matched cosmological outputs."""
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys

import h5py
import numpy as np

from g451_writer import check as check_writer


# ID of the tested build, binary digest, writer and reader ranks, old local step cap.
LAYOUT = {
    'l': ('g451_live_reader_l_1897471', '96ec3089fe8640418a4833e77914f3137cdb9fa36be64aa2f3d9d6e2260d0892',
          8, 32, 1202),
    'q': ('g451_qdirect_reader_1897171', '7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78',
          16, 64, 1133),
}
TEMPLATE = {'l': '7adc359ecef8efae11094e609281bf063e993aec36c7ff536740275464781468',
            'q': 'e7dce78f954588345aa05ca27e2ee66880f829d5bbf6a4e76c95ba21bdb5c890'}
RUNTIME = '141de52797318a506881ed8ff755f5c1b97d3d15814b6ca6a18c95ea968ca334'


# Source redshift, target redshift and LCDM checkpoint number. QUMOND
# can be one checkpoint ahead after the earlier split at z=34.
FIXED_EPOCHS = {'same39': (39, 29, 5), 'same29': (29, 24, 6), 'same24': (24, 19, 7),
                'same19': (19, 14, 8), 'same14': (14, 9, 9), 'same9': (9, 7, 10),
                'same7': (7, 4, 11), 'same4': (4, 3, 12), 'same3': (3, 2, 13),
                'same2': (2, 1, 14), 'same1': (1, 0, 15), 'qfirst39': (39, 29, 5)}
FIXED_PARENTS = {'same39': ('llf32', 'recover64'), 'qfirst39': ('recover64',),
                 'same29': ('early', 'early64', 'same39', 'qfirst39'),
                 'same24': ('standard', 'follow', 'same29', 'q24step1055'),
                 'same19': ('same24',), 'same14': ('same19',), 'same9': ('same14',), 'same7': ('same9',),
                 'same4': ('same7',), 'same3': ('same4',), 'same2': ('same3',), 'same1': ('same2',)}


# A future reviewed controller revision must pin (first input redshift,
# SHA-256 of the completed zoom comparison manifest). Never infer approval
# from a queue state, environment variable or the presence of a new binary.
CAPTURE_RELEASE = None
CAPTURE_READER = Path('/gpfs/kjhan/RAR_QUMOND/runs/g451_qdirect_capture_quTKUM88/ramses_final3d')
CAPTURE_BINARY = 'ec33df03f923b5373526350e2599ba4baa30d4401d5f3408ef1388344b784782'
CAPTURE_PARENTS = '7fd62ec3b68c780a9afc93476ead34590be1577e6af999aaeaa0da45e29a4325'
CAPTURE_TRIAL = Path('/gpfs/kjhan/RAR_QUMOND/runs/g451_q29_capture_Zn0A5kZq')


def capture_policy(model, route):
    if model != 'q' or CAPTURE_RELEASE is None or route not in FIXED_EPOCHS:
        return {}
    first, receipt = CAPTURE_RELEASE
    if (type(first) is not int or first > 29 or 'same'+str(first) not in FIXED_EPOCHS
            or not re.fullmatch('[a-f0-9]{64}', receipt)):
        raise ValueError('Invalid capture release')
    z = FIXED_EPOCHS[route][0]
    if z > first:
        return {}
    return dict(input_mode=127 if z == first else 255, output_mode=255,
                first_z=first, trial=1924588, artifacts_sha256=receipt)


def verified_reader(policy):
    trial = CAPTURE_TRIAL
    if (trial.resolve(strict=True) != trial or (trial/'FAILED').exists()
            or (trial/'COMPLETE').read_text().strip() != 'G451_Q29_CAPTURE_RESTART_VERIFIED'
            or (trial/'claimed/id').read_text().strip() != str(policy['trial'])
            or digest(trial/'artifacts.sha256') != policy['artifacts_sha256']):
        raise ValueError('Unverified capture restart')
    manifest = (trial/'artifacts.sha256').read_text().splitlines()
    for name in ('claimed/id', 'comparison.json', 'checkpoint.json', 'inputs.sha256', 'parents.sha256'):
        if digest(trial/name)+'  '+name not in manifest:
            raise ValueError('Changed capture evidence '+name)
    if (digest(trial/'inputs.sha256') != 'd2f8038b3135d60fc60ef6974fe40125b887246046e1ea1d5cf003213539221e'
            or digest(trial/'parents.sha256') != CAPTURE_PARENTS
            or CAPTURE_BINARY+'  '+str(CAPTURE_READER) not in (trial/'parents.sha256').read_text().splitlines()
            or CAPTURE_READER.resolve(strict=True) != CAPTURE_READER or digest(CAPTURE_READER) != CAPTURE_BINARY):
        raise ValueError('Different capture test or reader')
    return CAPTURE_READER


def capture_log(path, start, policy):
    marker = 'RAR_QUMOND_CAPTURE_RESTART_V1'
    with path.open() as log:
        events = [line.split() for line in log if marker in line]
    expected = [[marker, str(start), '127', '255']] if policy['input_mode'] == 127 else []
    if events != expected:
        raise ValueError('Unexpected capture transition in restart log')


def step_limit(route, model=None):
    # A 20 per cent contraction of the measured LCDM log(a) increment
    # takes z14 to z9 beyond 512 updates. The QUMOND clock still fits.
    if route == 'same14' and model == 'l':
        return 1024
    return 1024 if route in ('same7', 'same4', 'same3', 'same2', 'same1') else 512


def saved_step_limit(policy, model):
    """Read both generations of the z14 deck without relaxing any other cap."""
    route = policy.get('route')
    if 'coarse_step_limit' not in policy:
        return step_limit(route)  # legacy input, including the 512-step LCDM leg
    if (route != 'same14' or model != 'l' or type(policy['coarse_step_limit']) is not int
            or policy['coarse_step_limit'] != step_limit(route, model)):
        raise ValueError('Unexpected restart step allowance')
    return policy['coarse_step_limit']


def fixed_memory_gib(model, transport):
    if model == 'q':
        return 6
    return 10 if transport == 'llf_sonic_minmod' else 8


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def replace(text, key, old, new):
    assert len(re.findall(rf'(?im)^\s*{key}\s*=', text)) == 1, key
    text, n = re.subn(rf'(?m)^([ \t]*{key}=){re.escape(str(old))}$', lambda m: m[1]+str(new), text)
    assert n == 1, key
    return text


def edit_hydro_transport(text, transport, *, restore=False):
    if transport == 'hllc_minmod':
        return text
    assert transport == 'llf_sonic_minmod'
    for key, baseline, alternate in (('riemann', "'hllc'", "'llf'"), ('slope_type', 1, 9)):
        old, new = (alternate, baseline) if restore else (baseline, alternate)
        text = replace(text, key, old, new)
    return text


def verify_template(text, model, transport='hllc_minmod'):
    baseline = edit_hydro_transport(text, transport, restore=True)
    assert hashlib.sha256(baseline.encode()).hexdigest() == TEMPLATE[model]


def workspace(model, route):
    # The two original writers and the independent z39->29 QUMOND leg
    # keep the archived template. Expand only on a same-layout restart.
    if route == 'q24step1055' and model == 'q':
        route = 'same29'
    if route not in FIXED_EPOCHS or FIXED_EPOCHS[route][0] > 29:
        return {}
    return dict(sink_capacity=2000, particle_total=67108864 if model == 'q' else 256000000)


def apply_workspace(deck, model, policy, *, restore=False):
    expected = workspace(model, policy.get('route'))
    # Historical checkpoints without these fields must match the old
    # template byte for byte. Never infer a larger capacity from counts.
    if 'sink_capacity' not in policy and 'particle_total' not in policy:
        return deck
    assert expected and all(type(policy.get(k)) is int and policy[k] == v for k,v in expected.items())
    settings = [('nsinkmax', 8, expected['sink_capacity'])]
    if model == 'q':
        settings.append(('nparttot', 4194304, expected['particle_total']))
    for key, small, large in settings:
        old, new = (large, small) if restore else (small, large)
        deck = replace(deck, key, old, new)
    return deck


def check_state(state, model, z=29, *, same_size=False, sink_capacity=8):
    assert state['model'] == model and state['step'] > 621 and state['checkpoint_bytes'] > 0
    np.testing.assert_allclose(state['aexp'], 1/(1+z), rtol=1.e-11, atol=0)
    dm = 51043042 if model == 'l' else 0
    if same_size:
        assert f'same{z}' in FIXED_EPOCHS
        assert 0 <= state['active_stars'] <= state['cumulative_births']
        assert 0 <= state['sinks'] <= sink_capacity
        assert 0 <= state['nonzero_particle_epochs'] <= state['particles']
        assert state['particles'] >= dm + state['active_stars']
        assert (state['particles'] > dm + state['active_stars']) == (state['sinks'] > 0)
        return
    assert state['particles'] == dm
    assert all(state[k] == 0 for k in ('active_stars', 'cumulative_births', 'sinks', 'nonzero_particle_epochs'))


def interval(model, number, route):
    """Bind the epoch and writer to the selected route before inspecting the file."""
    old, high = LAYOUT[model][2:4]
    if route == 'q24step1055':
        assert model == 'q' and number == 7
        return None, 24, high
    if route in ('early', 'early64'):
        assert number == 5
        return 39, 29, high if route=='early64' and model=='q' else old
    if route == 'follow':
        assert number == 6
        return 29, 24, high
    if route in FIXED_EPOCHS:
        assert route != 'qfirst39' or model == 'q'
        previous, target, number_l = FIXED_EPOCHS[route]
        assert number == number_l or (model == 'q' and previous < 29 and number == number_l+1)
        return previous, target, high
    assert route == 'standard' and (number == 6 or (model == 'q' and number == 7))
    return 29, 24, old


def restore_limits(text):
    text = replace(text, 'ngridmax', 0, 5000000)
    return replace(text, 'npartmax', 0, 32000000)


def same_parent(parent, model, number, state, route):
    """These continuations never repartition a live checkpoint."""
    from g451_population import DM, snapshot
    prev, _, writer = interval(model, number, route)
    last = json.loads((parent/'policy.json').read_text())
    capacity = last.get('sink_capacity', 8)
    check_state(state, model, prev, same_size=True, sink_capacity=capacity)
    assert last['route'] in FIXED_PARENTS[route] and last['reader_ranks'] == writer
    assert last['output_number'] == number
    if prev == 39:
        path = verify_l32_z39(parent) if model == 'l' else verify_recovered_q39(parent)
    else:
        path = verify_output(parent, model)
    report, _ = snapshot(path, DM[model], writer, state, sink_capacity=capacity)
    return report


def prepare(model, parent, partner, number, ranks, builds, route='standard', *, peer=None):
    """Change domains only on an approved pre-stellar route."""
    build, identity, _, expected, cap = LAYOUT[model]
    prev, target_z, writer = interval(model, number, route)
    a, target_a = 1/(1+prev), 1/(1+target_z)
    assert ranks == expected
    state = json.loads((parent/'summary.json').read_text())
    same = route in FIXED_EPOCHS
    qumond_first = route == 'qfirst39'
    other = 'q' if model == 'l' else 'l'
    population = {}
    if same:
        assert ranks == writer
        population[model] = same_parent(parent, model, number, state, route)
        if qumond_first:
            assert peer is None and partner is None
        else:
            assert peer is not None and peer != parent
            assert partner == json.loads((peer/'summary.json').read_text())
            peer_policy = json.loads((peer/'policy.json').read_text())
            population[other] = same_parent(peer, other, peer_policy['output_number'], partner, route)
    else:
        check_state(state, model, prev)
        check_state(partner, other, prev)
    if not qumond_first:
        np.testing.assert_allclose(state['aexp'], partner['aexp'], rtol=1.e-11, atol=0)
    last = json.loads((parent/'policy.json').read_text())
    capture = capture_policy(model, route)
    if capture:
        identity = CAPTURE_BINARY
    start, end = last['start_step'], state['step']
    parent_stop = start + saved_step_limit(last, model)
    stop = end + step_limit(route, model)
    assert start < end <= parent_stop and last['scheduled_aout'] == a
    if prev == 39:
        assert (start == 621 if model == 'q' else start > 621)
        np.testing.assert_allclose(last['start_aexp'], 0.020007157295233967, rtol=1.e-11, atol=0)
    elif last.get('route') == 'q24step1055':
        assert route == 'same24' and model == 'q' and number == 8 and start == 1055
        assert 1/30 < last['start_aexp'] < 1/25
    elif same and prev < 29:
        parent_route = last['route']
        previous_z = FIXED_EPOCHS[parent_route][0] if parent_route in FIXED_EPOCHS else 29
        np.testing.assert_allclose(last['start_aexp'], 1/(1+previous_z), rtol=1.e-11, atol=0)
    else:
        assert start > 621
        np.testing.assert_allclose(last['start_aexp'], 1/(35 if number == 7 else 40), rtol=1.e-11, atol=0)
    assert last['expected_new_dumps'] == last['noutput'] == 1
    assert last['expected_backups'] == 0 and last['periodic_steps'] == 10**9
    src = parent/f'output_{number:05d}'/f'data_{number:05d}.h5'
    assert (src.parent/'COMPLETE').read_text().strip() == f'{number:05d}'
    if route == 'early64' and model == 'q':
        assert verify_recovered_q39(parent) == src
    if route == 'follow':
        assert last['route'] in ('early', 'early64') and verify_output(parent, model) == src
    assert not src.is_symlink() and src.stat().st_size == state['checkpoint_bytes']
    with h5py.File(src, 'r') as f:
        source_record = check_writer(f, model, writer)
        h = f['header'].attrs
        assert h['ncpu'].item() == writer and h['nstep_coarse'].item() == end
        assert h['levelmin'].item() == 8 and h['nlevelmax'].item() == 20
        np.testing.assert_allclose(h['aexp'].item(), state['aexp'], rtol=1.e-12, atol=0)
        assert f['particles'].attrs['npart_total'].item() == state['particles']
        if not same:
            assert f['sinks'].attrs['nsink'].item() == f['sinks'].attrs['nindsink'].item() == 0
        if model == 'q':
            assert h['qumond_source_generation'].item() == end
            assert h['qumond_source_mode'].item() == capture.get('input_mode', 127)
    old = apply_workspace((parent/'effective.nml').read_text(), model, last, restore=True)
    # Recover the entire verified control deck, including every hydro switch.
    template = replace(old, 'nrestart', number-1, 4)
    template = replace(template, 'nstepmax', parent_stop, cap)
    template = replace(template, 'aout', format(a, '.17g'), format(1/40, '.17g'))
    if model == 'l' and writer == ranks:
        template = restore_limits(template)
    transport = last.get('hydro_transport', 'hllc_minmod')
    verify_template(template, model, transport)
    text = replace(old, 'nrestart', number-1, number)
    text = replace(text, 'nstepmax', parent_stop, stop)
    text = replace(text, 'aout', format(a, '.17g'), format(target_a, '.17g'))
    if model == 'l' and writer != ranks:
        # Divide the existing totals between the new owners, as in the 8/32 tests.
        text = replace(text, 'ngridmax', 5000000, 0)
        text = replace(text, 'npartmax', 32000000, 0)
    capacity = workspace(model, route)
    text = apply_workspace(text, model, dict(route=route, **capacity))
    free = shutil.disk_usage('.').free
    estimated = state['checkpoint_bytes']
    if not qumond_first:
        estimated += partner['checkpoint_bytes']
    assert free > 2*estimated + 8*1024**3
    assert digest(Path('zoom_hydro_runtime.sh')) == RUNTIME
    source = verified_reader(capture) if capture else builds/build/'source/bin/ramses_final3d'
    assert digest(source) == identity
    deck = Path('effective.nml')
    with deck.open('x') as stream:
        stream.write(text)
    assert deck.read_text() == text
    target = Path('ramses_final3d')
    with source.open('rb') as inp, target.open('xb') as out:
        shutil.copyfileobj(inp, out)
    target.chmod(0o700)
    assert digest(target) == identity
    return dict(namelist=str(deck.resolve()), model=model, start_step=end, start_aexp=state['aexp'],
                input_number=number, output_number=number+1, writer_ranks=writer, reader_ranks=ranks,
                read_with=str(source), binary_sha256=identity, noutput=1, scheduled_aout=target_a,
                route=route, source_record=source_record, preserve_hilbert=writer == ranks,
                redshift=target_z, tout=1.e100, periodic_steps=10**9, fbackup=10**9, nstepmax=stop,
                expected_new_dumps=1, expected_backups=0, estimated_dump_bytes=state['checkpoint_bytes'],
                free_bytes=free, hydro_transport=transport, **capacity,
                **({'estimated_pair_bytes': estimated} if not qumond_first else {}),
                **({'coarse_step_limit': stop-end} if stop-end != step_limit(route) else {}),
                **({'capture': capture} if capture else {}),
                **({'population': population} if same else {}))


def verify_recovered_q39(run):
    """Check the native 64-rank writer and the approved z=39 deck."""
    assert re.fullmatch(r'g451_z39_q_[1-9][0-9]*', run.name)
    policy = json.loads((run/'policy.json').read_text())
    state = json.loads((run/'summary.json').read_text())
    overlap = json.loads((run/'overlap.json').read_text())
    assert policy['route']=='recover64' and policy['model']==state['model']==overlap['model']=='q'
    assert policy['namelist']==str((run/'effective.nml').resolve())
    transport = policy.get('hydro_transport', 'hllc_minmod')
    assert overlap.get('hydro_transport', 'hllc_minmod') == transport
    verify_template((run/'effective.nml').read_text(), 'q', transport)
    assert digest(run/'zoom_hydro_runtime.sh')==RUNTIME
    assert digest(run/'ramses_final3d')==LAYOUT['q'][1]
    assert policy['input_number']==4 and policy['output_number']==5
    assert [policy['writer_ranks'],policy['reader_ranks']]==[16,64]
    assert [overlap['writer_ranks'],overlap['reader_ranks']]==[16,64]
    assert overlap['step']==policy['start_step']==621 and policy['nstepmax']==1133
    assert overlap['verified_updates']==list(range(621,625)) and overlap['max_residual']<=1.e-9
    np.testing.assert_allclose([overlap['saved_aexp'],policy['start_aexp']], .020007157295233967,
                               rtol=1.e-12,atol=0)
    assert policy['scheduled_aout']==1/40 and policy['expected_new_dumps']==policy['noutput']==1
    assert policy['expected_backups']==0 and policy['periodic_steps']==10**9
    a, step = state['aexp'], state['step']
    assert np.isclose(a,1/40,rtol=1.e-11,atol=0) and 621<step<=1133
    out = run/'output_00005'
    assert (out/'COMPLETE').read_text().strip()=='00005'
    data = out/'data_00005.h5'
    assert not data.is_symlink() and data.stat().st_size==state['checkpoint_bytes']
    with h5py.File(data,'r') as f:
        writer = check_writer(f,'q',64)
        assert writer==json.loads((run/'writer.json').read_text())
        h = f['header'].attrs
        assert h['nstep_coarse'].item()==h['qumond_source_generation'].item()==step
        assert h['qumond_force_enabled'].item()==1 and h['qumond_source_mode'].item()==127
        np.testing.assert_allclose(h['aexp'].item(),a,rtol=1.e-12,atol=0)
        assert state['particles']==f['particles'].attrs['npart_total'].item()
        assert state['sinks']==f['sinks'].attrs['nsink'].item()
    return data


def verify_l32_z39(run):
    """Check the LLF checkpoint written by the native 32-rank reader."""
    assert re.fullmatch(r'g451_z39_l_[1-9][0-9]*', run.name)
    policy = json.loads((run/'policy.json').read_text())
    state = json.loads((run/'summary.json').read_text())
    overlap = json.loads((run/'overlap.json').read_text())
    assert policy['route'] == 'llf32' and policy['model'] == state['model'] == overlap['model'] == 'l'
    assert policy['hydro_transport'] == 'llf_sonic_minmod'
    assert policy['namelist'] == str((run/'effective.nml').resolve())
    assert digest(run/'zoom_hydro_runtime.sh') == RUNTIME
    assert digest(run/'ramses_final3d') == LAYOUT['l'][1]
    assert policy['input_number'] == 4 and policy['output_number'] == 5
    assert [policy['writer_ranks'], policy['reader_ranks']] == [8, 32]
    assert [overlap['writer_ranks'], overlap['reader_ranks']] == [8, 32]
    assert overlap['step'] == policy['start_step'] == 772 and policy['nstepmax'] == 1284
    np.testing.assert_allclose([overlap['saved_aexp'], policy['start_aexp']], .020007157295233967,
                               rtol=1.e-12, atol=0)
    assert policy['scheduled_aout'] == 1/40 and policy['expected_new_dumps'] == policy['noutput'] == 1
    assert policy['expected_backups'] == 0 and policy['periodic_steps'] == 10**9
    text = restore_limits((run/'effective.nml').read_text())
    text = replace(text, 'nstepmax', 1284, LAYOUT['l'][4])
    verify_template(text, 'l', policy['hydro_transport'])
    out = run/'output_00005'
    assert (out/'COMPLETE').read_text().strip() == '00005'
    data = out/'data_00005.h5'
    assert not data.is_symlink() and data.stat().st_size == state['checkpoint_bytes']
    assert 772 < state['step'] <= 1284
    np.testing.assert_allclose(state['aexp'], 1/40, rtol=1.e-11, atol=0)
    with h5py.File(data, 'r') as f:
        check_writer(f, 'l', 32)
        h = f['header'].attrs
        assert h['nstep_coarse'].item() == state['step']
        assert h['levelmin'].item() == 8 and h['nlevelmax'].item() == 20
        np.testing.assert_allclose(h['aexp'].item(), state['aexp'], rtol=1.e-12, atol=0)
        assert state['particles'] == f['particles'].attrs['npart_total'].item()
        assert state['sinks'] == f['sinks'].attrs['nsink'].item()
    return data


def check_q24_bridge(run, policy):
    """The sole intermediate dump from the 64-rank z29 to z24 allocation."""
    origin = Path('/gpfs/kjhan/RAR_QUMOND/runs/g451_z24_q_1927799')
    assert policy['model'] == 'q' and policy['route'] == 'q24step1055'
    assert policy['start_step'] == 1055 and policy['preserve_hilbert']
    assert policy['input_number'] == 7 and policy['output_number'] == 8
    assert policy['source_record']['writer'] == 64 and policy['source_record']['step'] == 1055
    assert policy['bridge_writer'] == 1927799 and policy['hydro_transport'] == 'llf_sonic_minmod'
    assert (origin/'jobcontrol.txt').read_text() == '1055 1\n'
    assert digest(origin/'inputs.sha256') == '2375d626473f23eb961e3b01e1d14951a7550b8c6637ec6ebe69a0afe217e4dc'
    path = origin/'output_00007/data_00007.h5'
    assert path.resolve(strict=True) == path and (run/'output_00007/data_00007.h5').resolve(strict=True) == path
    assert (path.parent/'COMPLETE').read_text().strip() == '00007'
    assert (run/'bridge.sha256').read_text().splitlines().count(policy['bridge_digest']+'  '+str(path)) == 1
    with h5py.File(path) as f:
        h = f['header'].attrs
        assert check_writer(f,'q',64) == policy['source_record']
        assert h['nstep_coarse'].item() == h['qumond_source_generation'].item() == 1055
        assert h['qumond_source_mode'].item() == 127 and h['qumond_sync_schema'].item() == 2
        assert h['qumond_previous_step'].item() == 1054 and h['qumond_force_enabled'].item() == 1
        epoch = h['aexp'].item()
    assert 1/30 < epoch < 1/25
    assert policy['population']['q']['step'] == 1055 and policy['population']['q']['aexp'] == epoch
    return epoch


def verify_output(run, model):
    """Check both sides of the restart, including the writer of the new file."""
    _, identity, _, reader, cap = LAYOUT[model]
    policy = json.loads((run/'policy.json').read_text())
    number = policy['input_number']
    prev, target_z, writer = interval(model, number, policy.get('route', 'standard'))
    assert re.fullmatch(rf'g451_z{target_z}_{model}_[0-9]+', run.name)
    assert policy['redshift'] == target_z
    if 'route' in policy:
        assert policy['preserve_hilbert'] == (reader == writer)
        assert policy['source_record']['writer'] == writer
        assert policy['source_record']['step'] == policy['start_step']
    if policy.get('route') in FIXED_EPOCHS:
        assert policy['preserve_hilbert'] and writer == reader
        branches = {'q'} if policy['route'] == 'qfirst39' else {'l', 'q'}
        assert set(policy['population']) == branches
        for branch, pop in policy['population'].items():
            assert pop['ranks'] == LAYOUT[branch][3]
            np.testing.assert_allclose(pop['aexp'], 1/(1+prev), rtol=1.e-11, atol=0)
        assert policy['population'][model]['step'] == policy['start_step']
    saved = json.loads((run/'overlap.json').read_text())
    summary = json.loads((run/'summary.json').read_text())
    capture = capture_policy(model, policy.get('route'))
    if policy.get('capture', {}) != capture:
        raise ValueError('Unscheduled change to capture policy')
    if capture:
        if policy['read_with'] != str(CAPTURE_READER):
            raise ValueError('Wrong capture reader')
        identity = CAPTURE_BINARY
        capture_log(run/'rank_0.log', policy['start_step'], capture)
    assert identity == policy['binary_sha256'] == digest(run/'ramses_final3d')
    assert digest(run/'zoom_hydro_runtime.sh') == RUNTIME
    assert str((run/'effective.nml').resolve()) == policy['namelist']
    assert saved['model'] == policy['model'] == summary['model'] == model
    assert saved['writer_ranks'] == policy['writer_ranks'] == writer
    assert saved['reader_ranks'] == policy['reader_ranks'] == reader
    assert saved['step'] == policy['start_step'] < summary['step'] <= policy['nstepmax']
    assert policy['nstepmax'] == saved['step'] + saved_step_limit(policy, model)
    expected_a = check_q24_bridge(run, policy) if policy.get('route') == 'q24step1055' else 1/(1+prev)
    np.testing.assert_allclose([saved['saved_aexp'], policy['start_aexp']], expected_a, rtol=1e-11, atol=0)
    np.testing.assert_allclose(summary['aexp'], 1/(1+target_z), rtol=1e-11, atol=0)
    assert policy['output_number'] == number+1 and policy['scheduled_aout'] == 1/(1+target_z)
    assert policy['noutput'] == policy['expected_new_dumps'] == 1
    assert policy['expected_backups'] == 0 and policy['periodic_steps'] == policy['fbackup'] == 10**9
    assert policy['tout'] == 1.e100
    # Undo only the allowed edits and recheck the whole verified z=39 template.
    old = apply_workspace((run/'effective.nml').read_text(), model, policy, restore=True)
    assert 0 <= summary['sinks'] <= policy.get('sink_capacity', 8)
    old = replace(old, 'nrestart', number, 4)
    old = replace(old, 'nstepmax', policy['nstepmax'], cap)
    old = replace(old, 'aout', format(1/(1+target_z), '.17g'), format(1/40, '.17g'))
    if model == 'l':
        old = restore_limits(old)
    verify_template(old, model, policy.get('hydro_transport', 'hllc_minmod'))
    output = run/f'output_{number+1:05d}'
    assert (output/'COMPLETE').read_text().strip() == f'{number+1:05d}'
    data = output/f'data_{number+1:05d}.h5'
    assert not data.is_symlink() and data.stat().st_size == summary['checkpoint_bytes']
    with h5py.File(data, 'r') as f:
        check_writer(f, model, reader)
        h = f['header'].attrs
        assert h['ncpu'].item() == reader and h['nstep_coarse'].item() == summary['step']
        assert h['levelmin'].item() == 8 and h['nlevelmax'].item() == 20
        np.testing.assert_allclose(h['aexp'].item(), summary['aexp'], rtol=1.e-12, atol=0)
        assert f['particles'].attrs['npart_total'].item() == summary['particles']
        assert f['sinks'].attrs['nsink'].item() == summary['sinks']
        if model == 'q':
            assert h['qumond_source_generation'].item() == summary['step']
            assert h['qumond_source_mode'].item() == capture.get('output_mode', 127)
            if capture:
                assert h['qumond_sync_schema'].item() == 2
                assert h['qumond_previous_step'].item() == summary['step']-1
                assert h['qumond_force_enabled'].item() == 1
                assert h['ngrid_current'].item() == sum(int(m['ngrid_per_cpu'][0]) for m in f['amr'].values())
    return data


if __name__ == '__main__':
    assert not sys.flags.optimize
    model, parent, number, ranks, builds, *route = sys.argv[1:]
    qumond_first = route == ['qfirst39']
    paired_fixed = route and route[0] in FIXED_EPOCHS and not qumond_first
    assert len(route) == 2 if paired_fixed else len(route) <= 1
    partner = None if qumond_first else json.loads(Path('partner.json').read_text())
    report = prepare(model, Path(parent), partner,
                     int(number), int(ranks), Path(builds), *route[:1], peer=Path(route[1]) if paired_fixed else None)
    print(json.dumps(report, indent=2, allow_nan=False))
