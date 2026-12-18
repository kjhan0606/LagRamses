"""Identify, but do not certify a restart from, a completed QUMOND snapshot."""
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import h5py
import numpy as np

root = Path(sys.argv[1])
out = Path(sys.argv[2])
prior = root / 'output_00005' / 'data_00005.h5'
log = (root / 'rank_0.log').read_text()
forbidden = re.compile(r'FATAL:|failed to converge|ERROR:|NaN/Inf detected|Native composite .*failed', re.I)
for rank in range(16):
    rank_log = root / f'rank_{rank}.log'
    if not rank_log.is_file() or forbidden.search(rank_log.read_text()):
        raise ValueError(f'missing rank log or fatal/convergence diagnostic: {rank_log}')

with h5py.File(prior, 'r') as f:
    reference = {k: np.array(v) for k, v in f['header'].attrs.items()}

checks = ('ncpu', 'ndim', 'boxlen', 'h0', 'omega_m', 'omega_l', 'omega_b',
          'levelmin', 'nlevelmax', 'qumond_sync_schema', 'qumond_source_mode',
          'qumond_force_enabled', 'qumond_mond_type', 'qumond_mu_type',
          'qumond_accelerations', 'qumond_gas_only', 'qumond_initial_particle_level')
errors = []
for index in (7, 6):
    folder = root / f'output_{index:05d}'
    path = folder / f'data_{index:05d}.h5'
    if not ((folder / 'COMPLETE').is_file() and path.is_file()):
        continue
    try:
        with h5py.File(path, 'r') as f:
            if not {'amr', 'coarse', 'domain', 'gravity', 'header', 'hydro', 'particles', 'sinks'} <= set(f):
                raise ValueError('required HDF5 groups are absent')
            h = {k: np.array(v) for k, v in f['header'].attrs.items()}
            for key in checks:
                if key not in reference or key not in h or not np.array_equal(h[key], reference[key]):
                    raise ValueError(f'header mismatch: {key}')
            scalar = lambda key: np.asarray(h[key]).reshape(-1).item()
            step = int(scalar('nstep_coarse'))
            a = float(scalar('aexp'))
            proper = float(scalar('qumond_proper_time'))
            time = float(scalar('time'))
            if not (step > int(reference['nstep_coarse'].item()) and 0 < a <= 1.0
                    and a > float(reference['aexp'].item()) and math.isfinite(time)
                    and math.isfinite(proper) and proper > float(reference['qumond_proper_time'].item())):
                raise ValueError('invalid checkpoint time or scale factor')
            if int(scalar('qumond_previous_step')) != step - 1 or int(scalar('qumond_source_generation')) != step:
                raise ValueError('QUMOND source generation is not synchronized')
            for key in ('dtold', 'dtnew'):
                if key not in h or not np.isfinite(h[key]).all() or np.any(h[key] < 0):
                    raise ValueError(f'invalid {key}')
            active_dt = h['dtnew'].reshape(-1)[int(scalar('levelmin')) - 1:int(scalar('nlevelmax'))]
            if not (active_dt.size and np.all(active_dt > 0) and np.all(active_dt == active_dt[0])):
                raise ValueError('QUMOND hierarchy timestep is not synchronized')
            if not re.search(r'RAR_QUMOND_EVOLVE_END_V1\s+' + str(step - 1) + r'\b', log):
                raise ValueError('completed previous QUMOND step is absent from rank 0 log')
        digest = hashlib.sha256()
        with path.open('rb') as stream:
            for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
                digest.update(block)
        result = {'status': 'restart_candidate_not_restart_validated', 'file': str(path),
                  'complete_marker': str(folder / 'COMPLETE'), 'bytes': path.stat().st_size,
                  'sha256': digest.hexdigest(), 'step': step, 'aexp': a, 'time': time,
                  'proper_time': proper, 'target_reached': bool(a >= 0.020),
                  'limitations': 'Header, synchronization markers and hash only; actual restart, force accuracy, tracer and stellar/sink identities require independent validation.'}
        out.write_text(json.dumps(result, indent=2) + '\n')
        print(json.dumps(result, indent=2))
        break
    except (OSError, KeyError, ValueError) as exc:
        errors.append(f'{path}: {exc}')
else:
    out.write_text(json.dumps({'status': 'no_usable_candidate', 'errors': errors}, indent=2) + '\n')
    raise SystemExit('No complete snapshot passed the recovery-candidate checks')
