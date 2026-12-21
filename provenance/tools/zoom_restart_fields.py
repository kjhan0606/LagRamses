"""Measure the cellwise change introduced by a QUMOND restart in a small AMR control."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np


def read_leaves(snap, key):
    mesh = snap['amr'][key]
    coords = np.stack([mesh[f'xg_{axis}'][:] for axis in (1, 2, 3)])
    order = np.lexsort(coords)
    assert np.unique(coords.T, axis=0).shape[0] == order.size
    flags = mesh['son_flag'][:].reshape(-1, 8)[order]
    assert np.isin(flags, [0, 1]).all()
    leaves = flags == 0
    def field(group, names):
        vectors = [snap[group][key][name][:].reshape(-1, 8)[order][leaves] for name in names]
        data = np.column_stack(vectors)
        assert np.isfinite(data).all()
        return data

    return coords[:, order], flags, {
        'acceleration': field('gravity', ['f_1','f_2','f_3']),
        'density': field('hydro', ['uold_1']),
        'momentum': field('hydro', ['uold_2','uold_3','uold_4']),
        'total_energy': field('hydro', ['uold_5'])}


def compare(reference, trial, epoch):
    totals = {}
    levels = {}
    volume = 0.
    with h5py.File(reference) as a, h5py.File(trial) as b:
        for f in (a,b):
            np.testing.assert_allclose(f['header'].attrs['aexp'].item(),epoch,rtol=1e-12,atol=0)
        for key in ('nstep_coarse','qumond_source_generation','levelmin'):
            assert a['header'].attrs[key].item() == b['header'].attrs[key].item()
        assert set(a['amr']) == set(b['amr'])
        for key in a['amr']:
            level = int(key.split('_')[1])
            if level < a['header'].attrs['levelmin'].item():
                continue
            ca, fa, va = read_leaves(a,key)
            cb, fb, vb = read_leaves(b,key)
            np.testing.assert_array_equal(ca,cb)
            np.testing.assert_array_equal(fa,fb)
            cell_volume = 8.**(-level)
            levels[key] = int((fa==0).sum())
            volume += levels[key]*cell_volume
            for name, data in va.items():
                if data.size == 0:
                    continue
                diff = vb[name] - data
                squares, scale, peak, peak_ref = totals.get(name, (0.,0.,0.,0.))
                totals[name] = (squares + cell_volume*np.sum(diff**2),
                                scale + cell_volume*np.sum(data**2),
                                max(peak,np.linalg.norm(diff,axis=1).max()),
                                max(peak_ref,np.linalg.norm(data,axis=1).max()))
    assert volume == 1.
    errors = {}
    for name,(squares,scale,peak,peak_ref) in totals.items():
        assert scale > 0 and peak_ref > 0
        errors[name] = dict(volume_relative_l2=float(np.sqrt(squares/scale)),
                            peak_error_over_peak_reference=float(peak/peak_ref))
    return dict(epoch=epoch, leaves_per_level=levels, errors=errors)


if __name__ == '__main__':
    parent = Path(sys.argv[1])
    report = {}
    for mode, index, epoch in [('fresh',1,.020003),('restart',2,.020009)]:
        file = f'output_{index:05}/data_{index:05}.h5'
        report[mode] = compare(Path(file),parent/mode/file,epoch)
    print(json.dumps(report,indent=2,allow_nan=False))
