"""Check G451 stellar births and the live particles across a restart."""
import hashlib
import json
import math
from pathlib import Path
import sys

import h5py
import numpy as np
from numpy.lib.recfunctions import repack_fields

from g451_live_header import counts
from peak_qpp_p3_epoch import particle_inventory


PENDING = ('agn_heat_pending_erg', 'agn_jet_pending_erg', 'agn_loading_pending_mass',
           'agn_deferred_pending_erg', 'agn_radiation_pending_erg')
DM = {'l': 51043042, 'q': 0}
DEFAULT_CAPTURE_LEDGER = 'smbh_capture_ledger_v1.jsonl'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def identities(dataset, start, length):
    # Legacy HDF5 files can declare 32 significant bits in an eight-byte
    # integer. Read all bytes with the file type to preserve signed cloud IDs.
    t = dataset.id.get_type()
    require(dataset.dtype == np.dtype('<i8') and t.get_precision() in (32, 64)
            and t.get_order() == h5py.h5t.ORDER_LE and t.get_offset() == 0, 'identity storage')
    result = np.empty(length, dtype='<i8')
    file_space = dataset.id.get_space()
    file_space.select_hyperslab((start,), (length,))
    dataset.id.read(h5py.h5s.create_simple((length,)), file_space, result, mtype=t)
    return result


def snapshot(path, expected_dm, ranks, summary=None, *, pre_stellar=False, sink_capacity=8):
    """Scan the species by slabs and keep the live stars in memory."""
    require(type(sink_capacity) is int and sink_capacity > 0, 'invalid sink capacity')
    header = counts(path.parent)
    types = header['hdf5']
    # The original LCDM reader left nDM at zero. Its text header alone
    # classed every dark matter particle as a cloud.
    legacy_header = (pre_stellar and expected_dm > 0
                     and types['total'] == expected_dm and types['sinks'] == 0
                     and header['header'] == dict(types, dm=0, clouds=expected_dm))
    require(header['ranks'] == ranks and (header['match'] or legacy_header),
            'writer or text header disagrees with HDF5')
    require(types['dm'] == expected_dm, 'unexpected dark matter population')
    with h5py.File(path) as f:
        p, s = f['particles'], f['sinks']
        inv = particle_inventory(f)
        epoch = f['header'].attrs['aexp'].item()
        if summary is not None:
            require(header['step'] == summary['step'] and epoch == summary['aexp'], 'checkpoint time')
            require(all(summary[k] == v for k, v in inv.items()), 'particle inventory disagrees with summary')
        n = inv['sinks']
        serial = s.attrs['nindsink'].item()
        # The slot count limits live sinks. The serial also counts retired IDs.
        require(0 <= n <= sink_capacity and serial >= n, 'black hole counters')
        if pre_stellar:
            require(serial == 0 and types['clouds'] == 0 and not any(inv[key] for key in (
                'active_stars', 'cumulative_births', 'sinks', 'nonzero_particle_epochs')),
                'parent must precede star formation and black hole seeding')
        bh, mass, pending = [], [], {}
        if n:
            require(s.attrs['agn_state_schema'].item() == 2 and s.attrs['agn_rt_enabled'].item() == 0,
                    'AGN source schema')
            bh = list(map(int, s['idsink'][:]))
            require(len(bh) == len(set(bh)) == n and 0 < min(bh) <= max(bh) <= serial, 'black hole IDs')
            mass = s['msink'][:].tolist()
            require(len(mass) == n and all(math.isfinite(v) and v > 0 for v in mass), 'black hole masses')
            for key in PENDING:
                values = s[key][:]
                require(values.shape == (n,) and np.isfinite(values).all() and (values >= 0).all(),
                        'invalid pending AGN source '+key)
                pending[key] = math.fsum(values)
        stars = np.empty(types['stars'], dtype=[('id','<i8'), ('formed','<f8'), ('initial','<f8'),
                                                ('mass','<f8'), ('metallicity','<f8'),
                                                ('proper','<f8'), ('feedback_age','<f8')])
        if len(stars):
            for field, name in [('tpp', 'proper stellar birth clock'), ('indtab', 'stellar feedback age')]:
                require(field in p and p[field].shape == (types['total'],)
                        and p[field].dtype.kind == 'f' and p[field].dtype.itemsize == 8,
                        'missing or invalid '+name)
        total = 0
        clouds = np.zeros(n, dtype=np.int64)
        sampled = np.zeros(n)
        for start in range(0, types['total'], 1 << 19):
            sl = slice(start, start+(1 << 19))
            tags = p['ptypep'][sl]
            if not np.any(tags):
                continue
            ids = identities(p['identity'], start, len(tags))
            live = tags == 1
            number = int(live.sum())
            if number:
                part = stars[total:total+number]
                part['id'] = ids[live]
                for key, field in [('formed','birth_epoch'),('initial','mp0'),('mass','mass'),
                                   ('metallicity','metallicity'), ('proper','tpp'),
                                   ('feedback_age','indtab')]:
                    part[key] = p[field][sl][live]
                total += number
            sample = tags == 2
            if sample.any():
                keys = ids[sample]
                require(((keys >= -n) & (keys < 0)).all(), 'lost cloud sign or invalid sink index')
                weight = p['mass'][sl][sample]
                require((weight > 0).all() and np.isfinite(weight).all(), 'cloud mass')
                clouds += np.bincount(-keys-1, minlength=n)
                sampled += np.bincount(-keys-1, weights=weight, minlength=n)
        require((clouds > 0).all() and int(clouds.sum()) == types['clouds'], 'missing cloud samples')
        np.testing.assert_allclose(sampled, mass, rtol=1.e-10, atol=0)
        stars.sort(order='id')
        require(total == inv['active_stars'] == len(stars), 'missing stellar ID')
        require((stars['id'] > 0).all() and (np.diff(stars['id']) > 0).all(), 'invalid or duplicate star')
        require(np.isfinite(stars['metallicity']).all() and (stars['metallicity'] >= 0).all(),
                'birth metallicity')
        require((stars['mass'] <= stars['initial']*(1+1.e-12)).all(), 'star exceeds birth mass')
        require(np.isfinite(stars['proper']).all(), 'nonfinite proper stellar birth clock')
        # The source driver advances indtab only after committing a feedback interval.
        # A newly formed star can still have zero age at the next output.
        age = stars['feedback_age']
        require(np.isfinite(age).all() and (age >= 0.).all(), 'invalid stellar feedback age')
        if len(stars) and 'qumond_proper_time' in f['header'].attrs:
            now = float(f['header'].attrs['qumond_proper_time'].item())
            require(math.isfinite(now) and (age <= now-stars['proper']).all(),
                    'feedback extends beyond the proper stellar age')
        # Keep the original five-column digest comparable to archived audits.
        legacy = repack_fields(stars[['id', 'formed', 'initial', 'mass', 'metallicity']])
        report = dict(step=header['step'], aexp=epoch, ranks=ranks, species=types, inventory=inv,
                      star_sha256=hashlib.sha256(legacy).hexdigest(), sink_serial=serial,
                      sink_ids=bh, sink_mass=mass, cloud_count=clouds.tolist(), cloud_mass=sampled.tolist(),
                      pending=pending)
        if len(stars):
            report['feedback_age_sha256'] = hashlib.sha256(repack_fields(stars[['id', 'feedback_age']])).hexdigest()
            report['proper_birth_sha256'] = hashlib.sha256(repack_fields(stars[['id', 'proper']])).hexdigest()
            report['proper_birth_range_code'] = [float(stars['proper'].min()), float(stars['proper'].max())]
        if legacy_header:
            report['legacy_text_header'] = header['header']
        return report, stars


def births(folder, n, start, end, continuous):
    """Read all MPI ranks. A terminal dump can precede additional diagnostics."""
    logged = {}
    for rank in range(n):
        with (folder/f'rank_{rank}.log').open() as stream:
            for line in stream:
                if not line.lstrip().startswith('RAR_STELLAR_BIRTH_V1 '):
                    continue
                fields = line.split()
                require(len(fields) == 14, 'incomplete birth event')
                step, _, _, identity = map(int, fields[1:5])
                if step == end or (continuous and step < start):
                    continue
                require(start <= step < end and identity > 0 and identity not in logged, 'unexpected birth event')
                # RAR_STELLAR_BIRTH_V1 writes texp as ES24.16. This is the
                # proper clock used for feedback, distinct from birth_epoch.
                proper, mass = (float(fields[i].replace('D','E')) for i in (5, 7))
                require(math.isfinite(proper) and math.isfinite(mass) and mass > 0, 'invalid birth event')
                logged[identity] = (mass, proper)
    return logged


def sink_captures(before, after, ledger, *, continuous=False):
    """Reconcile numerical capture events with the two live sink catalogues."""
    captures = []
    ledger_digest = None
    require(not ledger.is_symlink(), 'invalid sink capture ledger path')
    if ledger.exists():
        from validate_smbh_capture_ledger import validate_ledger

        require(ledger.is_file(), 'invalid sink capture ledger path')
        ledger_digest = hashlib.sha256(ledger.read_bytes()).hexdigest()
        report = validate_ledger(ledger, captures=captures)
        require(report.valid, 'invalid sink capture ledger: ' + '; '.join(report.errors))
        require(hashlib.sha256(ledger.read_bytes()).hexdigest() == ledger_digest,
                'sink capture ledger changed during validation')

    start, end = before['step'], after['step']
    old_serial, new_serial = before['sink_serial'], after['sink_serial']
    old_ids, final_ids = set(before['sink_ids']), set(after['sink_ids'])
    events, seen = [], set(final_ids)
    previous = (start, before['aexp'])
    for capture in captures:
        step, epoch = capture.begin.get('nstep_coarse'), capture.begin.get('aexp')
        require(type(step) is int and isinstance(epoch, (float, int))
                and not isinstance(epoch, bool) and math.isfinite(epoch), 'invalid sink capture time')
        if step == end or (continuous and step < start):
            continue
        require(start <= step < end and step >= previous[0]
                and (previous[1] <= epoch or math.isclose(epoch, previous[1], rel_tol=1.e-12))
                and (epoch <= after['aexp'] or math.isclose(epoch, after['aexp'], rel_tol=1.e-12)),
                'sink capture lies outside the checkpoint interval or is out of order')
        previous = step, epoch
        primary = capture.begin.get('primary_sink_id')
        members = {member['sink_id'] for member in capture.members}
        require(type(primary) is int and primary in members, 'sink capture lacks a survivor ID')
        seen.update(members)
        events.append(dict(uid=capture.uid, step=step, aexp=epoch, survivor=primary,
                           members=sorted(members)))

    born = seen - old_ids
    require(len(born) == new_serial - old_serial and all(old_serial < i <= new_serial for i in born),
            'sink serial and observed births disagree')
    live = old_ids | born
    for event in events:
        require(live.issuperset(event['members']), 'sink capture repeats a retired member')
        live.difference_update(i for i in event['members'] if i != event['survivor'])
    require(live == final_ids, 'live black hole IDs disagree with the capture record')
    return dict(ledger_sha256=ledger_digest, new_sink_ids=sorted(born), events=events)


def transition(parent, child, dm, ranks, logs, old=None, new=None, *, continuous=False,
               pre_stellar_writer=None, parent_sink_capacity=8, sink_capacity=8, capture_ledger=None):
    pre_stellar = pre_stellar_writer is not None
    before, first = snapshot(parent, dm, pre_stellar_writer if pre_stellar else ranks, old,
                             pre_stellar=pre_stellar, sink_capacity=parent_sink_capacity)
    after, last = snapshot(child, dm, ranks, new, sink_capacity=sink_capacity)
    require(before['step'] < after['step'] and before['aexp'] < after['aexp'], 'non-increasing time')
    index = np.searchsorted(last['id'], first['id'])
    require((index < len(last)).all() and np.array_equal(last['id'][index], first['id']), 'missing old star')
    for name in ('formed', 'initial', 'metallicity', 'proper'):
        np.testing.assert_array_equal(first[name], last[name][index], err_msg='changed birth data '+name)
    require((last['mass'][index] <= first['mass']*(1+1.e-12)).all(), 'old star gained mass')
    advanced = last['feedback_age'][index] > first['feedback_age']
    require((last['feedback_age'][index] >= first['feedback_age']).all(),
            'stellar feedback age regressed')
    require((advanced | (last['mass'][index] >= first['mass'])).all(),
            'stellar mass loss without advancing feedback age')
    fresh = np.ones(len(last), dtype=bool)
    fresh[index] = False
    require(((last['feedback_age'][fresh] > 0.) | (last['mass'][fresh] >= last['initial'][fresh])).all(),
            'new stellar mass loss without advancing feedback age')
    logged = births(logs, ranks, before['step'], after['step'], continuous)
    require(sorted(logged) == last['id'][fresh].tolist(), 'birth ledger and new IDs disagree')
    ids = sorted(logged)
    np.testing.assert_allclose([logged[k][0] for k in ids], last['initial'][fresh], rtol=2.e-7, atol=0)
    np.testing.assert_array_equal([logged[k][1] for k in ids], last['proper'][fresh],
                                  err_msg='stellar proper time disagrees with birth ledger')
    require(after['inventory']['cumulative_births']-before['inventory']['cumulative_births'] == len(logged),
            'birth counter increment')
    require(after['sink_serial'] >= before['sink_serial'], 'black hole serial regressed')
    capture_report = {}
    if capture_ledger is None:
        require(set(before['sink_ids']) <= set(after['sink_ids']), 'requires a separate black hole merger audit')
    else:
        capture_report['sink_captures'] = sink_captures(before, after, capture_ledger, continuous=continuous)
    return dict(before=before, after=after, preserved_stars=len(first), new_stars=len(logged),
                advanced_old_stars=int(advanced.sum()),
                advanced_new_stars=int((last['feedback_age'][fresh] > 0.).sum()),
                new_initial_mass=math.fsum(last['initial'][fresh]),
                old_stellar_mass_returned=math.fsum(first['mass']-last['mass'][index]),
                new_stellar_mass_returned=math.fsum(last['initial'][fresh]-last['mass'][fresh]),
                new_sink_ids=sorted(set(after['sink_ids'])-set(before['sink_ids'])), **capture_report)


def stellar_budget(path, audit):
    """Measure stellar birth and return separately for this box and interval."""
    from ramses_snapshot_units import physical_units
    with h5py.File(path) as f:
        h = f['header'].attrs
        epoch, width, h0, omega = (h[key].item() for key in ('aexp','boxlen_ini','h0','omega_m'))
    require(epoch == audit['after']['aexp'], 'stellar budget epoch')
    require(path.with_name('info_'+path.stem[-5:]+'.txt').is_file(), 'no recorded physical units')
    units = physical_units(path, epoch, width, h0, omega)
    unit = units.mass_msun
    old, new = (audit[side]['inventory'] for side in ('before','after'))
    require(old['active_stars'] == audit['preserved_stars'] and
            new['active_stars'] == old['active_stars']+audit['new_stars'], 'stellar count budget')
    formed = audit['new_initial_mass']
    lost = audit['old_stellar_mass_returned'] + audit['new_stellar_mass_returned']
    before, after = old['active_stellar_mass_code'], new['active_stellar_mass_code']
    np.testing.assert_allclose([after, new['active_initial_stellar_mass_code']],
                               [before+formed-lost, old['active_initial_stellar_mass_code']+formed],
                               rtol=1.e-10, atol=1.e-14*max(formed, before))
    result = dict(scope='whole simulation volume', existing_stars=audit['preserved_stars'],
                new_stars=audit['new_stars'], initial_stellar_mass_msun=before*unit,
                birth_mass_msun=formed*unit, stellar_mass_loss_msun=lost*unit,
                final_stellar_mass_msun=after*unit,
                final_black_hole_mass_msun=math.fsum(audit['after']['sink_mass'])*unit,
                code_mass_msun=unit)
    # Only differences on the proper clock have a common interpretation.
    # Old audit files lack this measurement even when star particles exist.
    if 'proper_birth_range_code' in audit['after']:
        first, last = audit['after']['proper_birth_range_code']
        require(new['active_stars'] > 0 and math.isfinite(first) and math.isfinite(last)
                and last >= first, 'invalid stellar formation interval')
        result['active_star_birth_span_myr'] = ((last-first) * units.time_seconds /
                                                (epoch**2 * 1.e6 * 365.25 * 86400.))
    return result


def check_capture_mode(child, model, audit):
    # The original QUMOND reader stops before merging. A ledger cannot
    # excuse missing IDs in a checkpoint from that executable.
    if model == 'q' and audit['sink_captures']['events']:
        with h5py.File(child, 'r') as f:
            require(f['header'].attrs.get('qumond_source_mode') == 255,
                    'unexpected QUMOND sink capture mode')


def production(model, parent, child, ranks, meta, *writer):
    """Audit one interval in the fixed-layout production run directory."""

    old_ranks = None
    if writer:
        old_ranks, = map(int, writer)
    def read(path):
        return json.loads(path.read_text())
    def capacity(directory):
        policy = directory/'policy.json'
        if not policy.is_file():
            return 8
        plan = read(policy)
        if 'sink_capacity' not in plan and 'particle_total' not in plan:
            return 8
        from g451_rank_epoch import apply_workspace
        require(plan['model'] == model, 'wrong model in restart metadata')
        apply_workspace((directory/'effective.nml').read_text(), model, plan, restore=True)
        return plan['sink_capacity']

    data = transition(Path(parent), Path(child), DM[model], int(ranks), Path.cwd(),
                      read(Path(meta)/'summary.json'), read(Path('summary.json')),
                      pre_stellar_writer=old_ranks, parent_sink_capacity=capacity(Path(meta)),
                      sink_capacity=capacity(Path.cwd()), capture_ledger=Path.cwd()/DEFAULT_CAPTURE_LEDGER)
    check_capture_mode(child, model, data)
    return data


if __name__ == '__main__':
    assert not sys.flags.optimize
    print(json.dumps(production(*sys.argv[1:]), indent=2, allow_nan=False))
