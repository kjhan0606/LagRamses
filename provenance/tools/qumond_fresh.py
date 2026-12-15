"""Controlled QUMOND birth test. Execute only in the isolated Slurm directory."""
import json
from pathlib import Path
import re
import shutil
import struct
import sys

import numpy as np


def prepare(parent):
    density = np.full((32,)*3, (32**3-8*512)/(32**3-8))
    density[16:18, 16:18, 16:18] = 512
    np.testing.assert_allclose(density.mean(), 1, atol=1e-14, rtol=0)
    for base in (Path('original'), Path('.')):
        (base/'ssp').mkdir()
        for path in (parent/'ssp').iterdir():
            shutil.copyfile(path, base/'ssp'/path.name)
    shutil.copyfile(parent/'on/ic_sink', 'original/prior/ic_sink')
    for level in (3, 4, 5):
        folder = Path(f'ic{level}')
        folder.mkdir()
        (Path('original')/folder).mkdir()
        n = 2**level
        tag = struct.pack('<i', 4*n*n)
        for path in (parent/folder).glob('ic_*'):
            shutil.copyfile(path, Path('original')/folder/path.name)
            raw = bytearray(path.read_bytes())
            h = struct.unpack('<4i9fi', raw[:56])
            if (h[:4] != (48, n, n, n) or h[-1] != 48 or h[8] != np.float32(.4)
                    or not h[9] == h[12] == np.float32(.0493017)):
                raise ValueError(path)
            struct.pack_into('<f', raw, 32, .02)
            if path.name in ('ic_deltab', 'ic_velbx', 'ic_velby', 'ic_velbz'):
                field = np.zeros((n,)*3)
                if path.name == 'ic_deltab':
                    field = density.reshape(*(n, 32//n)*3).mean((1, 3, 5))-1
                elif path.name == 'ic_velbx' and level == 5:
                    # GRAFIC planes have x as the fastest axis.
                    field[16:18, 16, 16:18] = 100
                    field[16:18, 17, 16:18] = -100
                raw[56:] = b''.join(tag+p.astype('<f4').tobytes()+tag for p in field)
            (folder/path.name).write_bytes(raw)


def audit(name):
    from check_qumond_cosmo_step import records
    log = (Path(name)/'run.log').read_text()
    label = 'RAR_NATIVE_SINK_INVENTORY_V1'
    log = re.sub(label+r'\s*', label, log)
    steps = np.arange(8)
    rows = []
    for stage in ('creation', 'accretion', 'feedback'):
        for when in ('before_', 'after_'):
            row = records(log, label+when+stage, 13)
            np.testing.assert_array_equal(row[:, 0], steps)
            rows.append(row)
    pre, born, start, end, cold, hot = rows
    stars = records(log, 'RAR_NATIVE_STELLAR_ROSTER_V1', 6)
    np.testing.assert_array_equal(stars[:, 0], steps)
    src = records(log, 'RAR_NATIVE_SINK_SOURCE_V1', 7)
    if not len(src) or not np.isin(src[:, 2], [0, 1]).all():
        raise ValueError('Invalid gravity source roster')
    np.testing.assert_allclose(src[:, 4], src[:, 5], rtol=1e-12, atol=0)
    heat = hot[:, 7]-cold[:, 7]
    growth = end[:, 8]-start[:, 8]
    error = (born[:, 3:7]-pre[:, 3:7])+(born[:, 8:12]-pre[:, 8:12])
    np.testing.assert_allclose(error, 0, rtol=0, atol=2e-12)
    birth = None
    if name == 'seed':
        birth, = np.flatnonzero(born[:, 2]-pre[:, 2] == 1).tolist()
        before, after = steps > birth, steps >= birth
        if (stars[birth, 3] <= 0 or born[birth, 8] <= 0 or
                pre[birth, 3] <= born[birth, 3] or not (src[:, 2] == 1).any()):
            raise ValueError('Missing stellar population, gas debit or sink mass')
    else:
        before = after = np.full(8, name == 'original/prior')
        if name == 'empty':
            np.testing.assert_array_equal(stars[:, 3], 0)
        np.testing.assert_array_equal(src[:, 2], int(after[0]))
    np.testing.assert_array_equal(pre[:, 2], before)
    np.testing.assert_array_equal(pre[~before, 8], 0)
    for row in rows[1:]:
        np.testing.assert_array_equal(row[:, 2], after)
    np.testing.assert_array_equal(growth[~before], 0)
    np.testing.assert_array_equal(heat[~before], 0)
    return dict(birth_step=birth, stars=stars[:, 3].tolist(), mass=born[:, 8].tolist(),
                mass_momentum_error=np.max(abs(error), axis=0).tolist(),
                growth=growth.tolist(), heat=heat.tolist())


if __name__ == '__main__':
    if sys.argv[1] == 'prepare':
        prepare(Path(sys.argv[2]))
    elif sys.argv[1] == 'audit':
        sys.path.insert(0, str(Path.cwd()/'tests'))
        print(json.dumps({n: audit(n) for n in ('original/prior', 'empty', 'seed')},
                         indent=2, allow_nan=False))
    else:
        raise ValueError(sys.argv)
