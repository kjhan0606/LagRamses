"""Audit the complete particle IDs in the actual LCDM restart copies."""
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from g451_repack import base_lookup, owner, permutation, stored_values, verify_source, ZOOM, STELLAR


def audit(name, spec, number, ranks):
    path = Path(name)
    layout = json.loads((path/'layout.json').read_text())
    table = base_lookup(layout['cuts_base'], layout['prefix_bits_per_axis'])
    with h5py.File(path/f'original/data_{number}.h5','r') as first, \
         h5py.File(path/f'output_{number}/data_{number}.h5','r') as last:
        verify_source(first, last, 'l', spec, 8, ranks)
        p, q = first['particles'], last['particles']
        pos = [p[f'x_{j}'][:] for j in (1,2,3)]
        owners = owner(table,pos)
        del pos
        counts, order = permutation(owners,ranks)
        np.testing.assert_array_equal(q['npart_per_cpu'][:],counts)
        types = p['ptypep'][:][order]
        np.testing.assert_array_equal(types, q['ptypep'][:])
        before, after = p['identity'], q['identity']
        assert before.id.get_type() == after.id.get_type()
        ftype = before.id.get_type()
        # Reproduce both read paths, including the old high-level conversion.
        a, b = stored_values(before)[order], stored_values(after)
        bad = a != b
        converted = np.count_nonzero(before[:][order] != after[:])
        out = dict(storage_bytes=ftype.get_size(), precision_bits=ftype.get_precision(),
                   particles=len(a), numeric_read_differences=int(converted),
                   native_read_differences=int(np.count_nonzero(bad)),
                   min_original=int(a.min()), max_original=int(a.max()),
                   original_reordered_sha256=hashlib.sha256(a).hexdigest(),
                   copy_sha256=hashlib.sha256(b).hexdigest(),
                   by_type={str(t):int(np.count_nonzero(bad & (types==t))) for t in (0,1,2)})
        if spec.clouds:
            out.update(original_cloud_ids=np.unique(a[types==2]).tolist(),
                       copied_cloud_ids=np.unique(b[types==2]).tolist())
        return out


cases = {'fine': (STELLAR['l'],'00001',16),'oct': (STELLAR['l'],'00001',16),
         'repaired': (STELLAR['l'],'00001',16), 'zoom': (ZOOM['l'],'00003',32)}
result = {}
for name, spec in cases.items():
    result[name] = audit(name, *spec)
    print(name, result[name], flush=True)
    Path('words.json').write_text(json.dumps(result, indent=2)+'\n')
assert result['repaired']['native_read_differences'] == 0
assert result['repaired']['copied_cloud_ids'] == [-1]
