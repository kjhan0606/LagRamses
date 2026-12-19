"""Compare early QUMOND and LCDM zoom fields at the same expansion factor."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from peak_common_increment import align, control, measure
from peak_zoom_curl import load_leaves
from ramses_snapshot_units import M_PER_KPC, physical_units


def load(branch, path, field, target):
    values, mask, origin, epoch = load_leaves(branch, path, field=field, expected_epoch=target)
    with h5py.File(path) as h:
        header = h['header'].attrs
        attr = lambda key: np.asarray(header[key]).item()
        units = physical_units(path, epoch, attr('boxlen_ini'), attr('h0'), attr('omega_m'))
    factor = units.box_kpc * M_PER_KPC / units.time_seconds
    factor = factor / units.time_seconds if field == 'gravity' else factor / 1000
    values *= factor
    return (values, mask, origin), dict(aexp=epoch, dx_kpc=units.box_kpc / 16384,
                                       tagged=int(mask.sum()), origin=origin.tolist(),
                                       unit_source=units.source)


def compare(q_path, l_path, target):
    result = {'aexp': target, 'redshift': 1 / target - 1,
              'scope': ('Early-universe common-L14 field differences at the same scale factor. '
                        'This is not a rotation curve, RAR measurement, or a match in cosmic proper time.')}
    for field in ('gravity', 'velocity'):
        q, qi = load('q', q_path, field, target)
        l, li = load('l', l_path, field, target)
        np.testing.assert_allclose(qi['aexp'], li['aexp'], rtol=1e-10, atol=0)
        np.testing.assert_allclose(qi['dx_kpc'], li['dx_kpc'], rtol=1e-8, atol=0)
        qf, lf, depth = align(q, l)
        common = {str(k): int((depth >= k).sum()) for k in (1, 3, 6)}
        table = {str(sep): measure(qf, lf, depth, sep) for sep in (1, 4, 16)}
        label = 'increments_ms2' if field == 'gravity' else 'increments_kms'
        if field == 'gravity':
            result.update(q=qi, l=li, common_cells=common)
        else:
            assert result['q'] == qi and result['l'] == li and result['common_cells'] == common
            for sep in table:
                for cut in table[sep]:
                    assert table[sep][cut]['pairs'] == result['increments_ms2'][sep][cut]['pairs']
        result[label] = table
        del q, l, qf, lf, depth
    return result


if __name__ == '__main__':
    assert control() == {'control': True}
    if sys.argv[1:] == ['test']:
        print(json.dumps({'control': True}))
    else:
        assert len(sys.argv) == 4
        print(json.dumps(compare(Path(sys.argv[1]), Path(sys.argv[2]), float(sys.argv[3])),
                         indent=2, allow_nan=False))
