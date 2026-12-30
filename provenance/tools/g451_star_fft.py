"""Compare the G451 QUMOND solvers on the four-rank primordial stellar control."""
import json
from pathlib import Path
import re

import h5py
import numpy as np


def rows(log, marker, n):
    parts = log.split(marker)[1:]
    values = [[float(s) for s in t.split(None, n)[:n]] for t in parts]
    data = np.asarray(values, dtype=float).reshape(len(parts), n)
    assert np.isfinite(data).all(), marker
    return data


def inspect_arm(name):
    root = Path(name, 'resume')
    routes, births, chemistry = [], {}, {}
    for rank in range(4):
        text = (root / f'rank_{rank}.log').read_text()
        if not rank:
            pub = rows(text, 'RAR_QUMOND_PUBLICATION_V1', 10)
            clock = rows(text, 'RAR_QUMOND_EVOLVE_END_V1', 5)
            np.testing.assert_array_equal(clock[:, 0], np.arange(192, 200))
            np.testing.assert_allclose(clock[:, 3], 0.0025, rtol=0, atol=1e-14)
            assert len(pub) >= 17 and pub[0, 0] == 192 and pub[-1, 0] == 199
            assert np.max(abs(pub[:, 5:7])) <= 1e-9 and np.max(abs(pub[:, 7])) <= 1e-12
            times = [float(x) for x in re.findall(r'Time elapsed since last coarse step:\s+(\S+)', text)]
        route = rows(text, 'RAR_QUMOND_SPARSE_FFT_V1', 4)
        if name == 'reference':
            assert not len(route)
        else:
            assert len(route) == 2 * len(pub) and np.all(route[:, 0] == 8)
            assert np.all(route[:, 1:3] > 0) and np.all(route[:, 1] <= 512)
            routes.append(route)
        for label, width, store in (('RAR_STELLAR_BIRTH_V1', 13, births),
                                    ('RAR_BIRTH_COMPOSITION_V1', 17, chemistry)):
            for rec in rows(text, label, width):
                key = int(rec[3])
                assert key not in store and rec[1] == 7 and 192 <= rec[0] < 200
                store[key] = [rank, *rec.tolist()]
    stats = dict(publications=len(pub), max_residual=np.max(abs(pub[:, 5:7])),
                 seconds=times, new_stars=[])
    if routes:
        total = np.stack(routes).sum(axis=0)
        np.testing.assert_array_equal(total[:, 1], total[:, 2])
        assert np.all(total[:, 3] == 512) and np.all(total[:, 1] >= 512)
        stats.update(routes=len(total), fraction_returned=total[:, 1].mean() / (4 * 512))
    with h5py.File(root/'output_00001/data_00001.h5') as first, \
            h5py.File(root/'output_00002/data_00002.h5') as last:
        old = first['particles/identity'][:]
        p = last['particles']
        ids = p['identity'][:]
        old = set(old[old > 0])
        new = set(ids[ids > 0])
        assert len(old) == 83 and len(new) == 85 and old <= new
        assert births.keys() == chemistry.keys() == new - old
        for star in sorted(births):
            i, = np.flatnonzero(ids == star)
            b, c = births[star], chemistry[star]
            assert b[:5] == c[:5] and p['ptypep'][i] == 1
            assert b[7] == p['mp0'][i] > 0 and c[5] == p['metallicity'][i] == 0
            stats['new_stars'].append(dict(identity=star, step=int(b[1]), rank=b[0],
                                         initial_mass=b[7], metallicity=c[5]))
    return stats, pub, clock, births, chemistry


def main():
    a, x, u, births, chemistry = inspect_arm('reference')
    b, y, v, other, comp = inspect_arm('sparse')
    np.testing.assert_array_equal(x, y)
    np.testing.assert_array_equal(u, v)
    assert other == births and chemistry == comp
    matched = {}
    with h5py.File('reference/resume/output_00002/data_00002.h5') as left, \
            h5py.File('sparse/resume/output_00002/data_00002.h5') as right:
        def datasets(f):
            keys = set()
            f.visititems(lambda k, z: keys.add(k) if isinstance(z, h5py.Dataset) else None)
            return keys
        keys = datasets(left)
        assert keys == datasets(right)
        for key in sorted(keys):
            group = key.split('/')[0]
            x, y = left[key], right[key]
            assert x.shape == y.shape and x.dtype == y.dtype, key
            data = x[()]
            if x.dtype.kind == 'f':
                assert np.isfinite(data).all(), key
            np.testing.assert_array_equal(data, y[()], err_msg=key)
            matched[group] = matched.get(group, 0) + 1
        assert {'amr', 'hydro', 'particles', 'gravity'} <= matched.keys()
    print(json.dumps(dict(reference=a, sparse=b, equal_datasets=matched), indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
