"""Check the writer of an original G451 file independently of the reader size."""
import hashlib
import json
from pathlib import Path
import sys

import h5py
import numpy as np

TABLE = 5459848
RANK = TABLE + 2
TABLE_SHA = 'a69c395b338ae24fa852f9646a75d4bf3dbb42ecca6e0c997e7d15ba0c36c4a4'
SOURCE = 'particles/stellar_source_model_values'


class WriterMismatch(ValueError):
    """The declared writer and the saved stellar record disagree."""


def check(f, model, writer, *, mass_cut_refine=2.45486929391821240e-11):
    """Check the two production builds, including the pre-stellar source tables."""
    if model not in ('q', 'l') or writer <= 0:
        raise ValueError('Unknown G451 writer')
    n = f['header'].attrs['ncpu'].item()
    if n != writer:
        raise ValueError(f'Unexpected checkpoint writer {n}, expected {writer}')
    data = f[SOURCE]
    size = TABLE + (20 if model == 'l' else 2)
    if (data.shape != (size,) or data.dtype != np.dtype('<f8')
            or f['particles'].attrs['stellar_source_model_enabled'].item() != 1):
        raise ValueError('Unrecognized stellar source format')
    values = data[:]
    physical = hashlib.sha256(values[:TABLE]).hexdigest()
    if physical != TABLE_SHA:
        raise ValueError('Stellar tables changed')
    # phase0_source_identity stores the writer for RAR_POPIII_L_MPI only.
    suffix = [15, 1]
    if model == 'l':
        if values[RANK] != n:
            raise WriterMismatch(f'header/ncpu={n}, {SOURCE}[{RANK}]={values[RANK]:g}')
        suffix = [16, 1, n, 8, 20, 1, 18, 20, .5, .5, mass_cut_refine,
                  1, .15, 1., 0, 1, 1, 1, 1, 1]
    np.testing.assert_array_equal(values[TABLE:], suffix)
    # A matching pair of counters alone cannot establish a valid layout.
    if any(f['domain/bound_key'+part].shape != (n+1,) for part in ('', '_middle', '_low')):
        raise ValueError('Hilbert boundary count disagrees with header')
    for mesh in f['amr'].values():
        counts = mesh['ngrid_per_cpu'][:]
        if counts.shape != (n,) or np.min(counts) < 0 or counts.sum() != mesh.attrs['ngrid_total'].item():
            raise ValueError('AMR writer counts disagree at '+mesh.name)
    particle = f['particles']
    if 'npart_per_cpu' in particle:
        counts = particle['npart_per_cpu'][:]
        if counts.shape != (n,) or np.min(counts) < 0 or counts.sum() != particle.attrs['npart_total'].item():
            raise ValueError('Particle writer counts disagree')
    return dict(model=model, writer=n, stellar_writer=n if model == 'l' else None,
                step=f['header'].attrs['nstep_coarse'].item(),
                source_sha256=hashlib.sha256(values).hexdigest(), table_sha256=physical)


def inspect(path, model, writer, reader):
    with h5py.File(path, 'r') as f:
        return dict(check(f, model, writer), path=str(Path(path).resolve()), reader=reader,
                    preserve_hilbert=reader == writer)


if __name__ == '__main__':
    if sys.flags.optimize:
        raise RuntimeError('Run without Python optimization')
    path, model, writer, reader = sys.argv[1:]
    print(json.dumps(inspect(path, model, int(writer), int(reader)), indent=2))
