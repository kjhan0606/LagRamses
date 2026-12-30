"""Compare both converted G451 files as logical HDF5 objects, in bounded memory."""
from pathlib import Path
import hashlib
import json
import sys

import h5py
import numpy as np

from g451_writer import SOURCE, RANK, WriterMismatch, check, inspect


def compare(bad, good, original):
    a, b = [], []
    bad.visit(a.append)
    good.visit(b.append)
    assert a == b
    changed, nbytes, datasets, attrs = [], 0, 0, 0
    for name in ['/'] + a:
        x, y = bad[name], good[name]
        assert type(x) is type(y) and set(x.attrs) == set(y.attrs), name
        for k in x.attrs:
            u, v = np.asarray(x.attrs[k]), np.asarray(y.attrs[k])
            assert u.dtype == v.dtype and u.shape == v.shape and np.array_equal(u, v), (name, k)
            attrs += 1
        if isinstance(x, h5py.Group):
            continue
        assert x.shape == y.shape and x.dtype == y.dtype and not x.dtype.hasobject, name
        datasets += 1
        nbytes += x.size*x.dtype.itemsize
        if name == SOURCE:
            u, v = x[:], y[:]
            assert np.array_equal(u.view('u8'), original[name][:].view('u8'))
            changed = np.flatnonzero(u.view('u8') != v.view('u8')).tolist()
            assert changed == [RANK] and u[RANK] == 8 and v[RANK] == 32
            continue
        stride = max(1, int(16*1024**2 / (x.dtype.itemsize * max(1, np.prod(x.shape[1:])))))
        for i in range(0, x.shape[0] if x.ndim else 1, stride):
            sl = slice(i, i+stride) if x.ndim else ()
            assert np.asarray(x[sl]).tobytes() == np.asarray(y[sl]).tobytes(), (name, i)
    assert changed == [RANK]
    return dict(datasets=datasets, attributes=attrs, dataset_bytes=nbytes, changed_dataset=SOURCE,
                changed_float64_indices=changed, old_value=8, new_value=32)


def replay(base):
    parent = base/'runs/g451_extend_l_1804770/output_00003/data_00003.h5'
    q = base/'runs/g451_step621_q_1804835/output_00004/data_00004.h5'
    bad, good = (base/f'analysis/g451_repack_{job}/output_00003/data_00003.h5'
                 for job in (1895712, 1896246))
    result = dict(native_l=inspect(parent, 'l', 8, 32), native_q=inspect(q, 'q', 16, 64),
                  corrected=inspect(good, 'l', 32, 32))
    with h5py.File(bad, 'r') as x, h5py.File(good, 'r') as y, h5py.File(parent, 'r') as src:
        try:
            check(x, 'l', 32)
        except WriterMismatch as e:
            result['rejected'] = dict(reason=str(e), path=str(bad),
                                      source_sha256=hashlib.sha256(x[SOURCE][:]).hexdigest())
        else:
            raise AssertionError('Accepted the input of failed job 1895769')
        result['comparison'] = compare(x, y, src)
    assert result['rejected']['source_sha256'] == result['native_l']['source_sha256']
    return result


if __name__ == '__main__':
    assert not sys.flags.optimize
    print(json.dumps(replay(Path(sys.argv[1])), indent=2, allow_nan=False))
