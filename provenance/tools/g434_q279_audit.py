"""Identify the failed update without endorsing the aborted trajectory."""
from pathlib import Path
import json
import re
import h5py
import numpy as np
from check import ROOT, inspect, records, write

bad = re.compile(r'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|'
                 r'composite .*failed|neg(?:_cells)?=\s*[1-9]|nonpositive raw|'
                 r'Too many iterations in solve_cooling|ERROR in solve_cooling|MPI_Abort', re.I)
pat = r'RAR_QUMOND_SOURCE_GENERATION_V1\s+(\d+)\s+(\S+)\s+(\d+)'
baseline = None
for rank in range(16):
    text = (ROOT / f'rank_{rank}.log').read_text()
    rows = list(re.finditer(pat, text))
    seq = [m.groups() for m in rows]
    if rank == 0:
        baseline = seq
        ends = records(text, 'RAR_QUMOND_EVOLVE_END_V1', 5)
        starts = records(text, 'RAR_QUMOND_EVOLVE_BEGIN_V1', 5)
        fields = records(text, 'RAR_QUMOND_PUBLICATION_V1', 10)
        np.testing.assert_array_equal(starts[:, 0], np.arange(195, 280))
        np.testing.assert_array_equal(ends[:, 0], np.arange(195, 279))
        np.testing.assert_allclose(starts[:, 2], .085, rtol=0, atol=1e-12)
        np.testing.assert_allclose(ends[:, 2], starts[1:, 1], rtol=0, atol=1e-11)
        assert np.isfinite(fields).all() and np.abs(fields[:, 5:7]).max() <= 1e-9
        assert np.abs(fields[:, 7]).max() <= 1e-12
        assert [(int(i), int(k)) for i, _, k in seq if i != k] == [(i, i+1) for i in range(195, 279)]
    assert seq == baseline and seq[-1][2] == '279'
    assert not bad.search(text[:rows[-1].end()]), rank
    tail = text[rows[-1].end():]
    errors = [line.strip() for line in tail.splitlines() if bad.search(line)]
    if rank == 1:
        assert len(errors) == 5, errors
        for line, phase in zip(errors, ('godunov+sync', 'cooling')):
            assert phase in line and 'lev=12' in line and re.search(r'eint_min=\s*-3\.174E-14 neg=\s*1\b', line)
        assert 'publication failed' in errors[2] and 'nonpositive raw' in errors[3] and 'MPI_Abort' in errors[4]
        failure = errors
    elif rank == 0:
        assert len(errors) == 1 and 'STEP 1765640.0' in errors[0] and 'CANCELLED' in errors[0]
    else:
        assert not errors, errors

saved = json.loads(Path('saved.json').read_text())
p = ROOT / 'output_00006/data_00006.h5'
assert str(p) == saved['file'] and p.resolve() == p and p.stat().st_size == saved['size']
assert not (ROOT/'COMPLETE').exists() and not (ROOT/'output_00007').exists()
with h5py.File(p) as f, h5py.File(ROOT/'output_00005/data_00005.h5') as prev:
    h = f['header'].attrs
    for key in ('ncpu ndim boxlen h0 omega_m omega_l omega_b levelmin nlevelmax qumond_sync_schema '
                'qumond_source_mode qumond_force_enabled qumond_mond_type qumond_mu_type '
                'qumond_accelerations qumond_gas_only qumond_initial_particle_level').split():
        np.testing.assert_array_equal(h[key], prev['header'].attrs[key])
    for k, v in saved['header'].items():
        assert h[k].item() == v
    for k in ('dtold', 'dtnew'):
        assert np.isfinite(h[k]).all() and (h[k] >= 0).all()
    np.testing.assert_allclose(h['dtnew'].reshape(-1)[7:13], [.085]*6, atol=1e-12, rtol=0)
    proper = h['qumond_proper_time'].item()
    assert proper > prev['header'].attrs['qumond_proper_time'].item()
write('candidate.json', dict(step=276, aexp=saved['header']['aexp'], time=saved['header']['time'],
      bytes=p.stat().st_size, proper_time=proper, status='diagnostic_only'))
ref = inspect(p, ROOT, 6)
assert ref['leaves'] == saved['gas']['leaves'] and ref['min_eint'] > 0
np.testing.assert_allclose(ref['min_eint'], saved['gas']['min_energy_density_code'], atol=0, rtol=1e-9)
write('failure.json', dict(parent=1765640, failed_step=279, failed_start=starts[-1, 1],
      failed_end=starts[-1, 1]+starts[-1, 2], previous_cap=.085, ranks=16, records_per_rank=len(seq),
      events=failure, status='failed_parent_do_not_promote', restart_test_from=276))
