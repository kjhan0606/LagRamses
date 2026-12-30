"""Check a G451 sparse FFT restart against a full FFT restart in the same allocation."""
import json
from pathlib import Path
import sys

import numpy as np

from g451_regrid import compare_samples, read_arm, records


def profile(name, fields):
    root = Path(name)
    traces, routes = [], []
    iterations = fields[:,3:5].astype(int).ravel()
    for rank in range(16):
        log = (root/f'rank_{rank}.log').read_text()
        trace = records(log, 'RAR_QUMOND_GMRES_PROFILE_V1', 6)
        np.testing.assert_array_equal(trace[:,1], iterations[iterations>0])
        assert (trace[:,2]>0).all() and (trace[:,3:]>=0).all()
        traces.append(trace)
        route = records(log, 'RAR_QUMOND_SPARSE_FFT_V1', 4)
        if name == 'reference':
            assert len(route) == 0
        else:
            assert len(route) == len(iterations) and (route[:,0]==256).all()
            assert (route[:,1:3]>0).all() and (route[:,1]<=256**3).all()
            routes.append(route)
    times = np.stack(traces)[:,:,2:].sum(axis=1)
    info = dict(max_seconds_across_ranks=dict(zip(
        ('gmres','preconditioner','operator','orthogonalization'),times.max(axis=0))))
    if routes:
        values = np.stack(routes).sum(axis=0)
        np.testing.assert_array_equal(values[:,1], values[:,2])
        assert (values[:,3] == 256**3).all() and (values[:,1]>=values[:,3]).all()
        info.update(returned_cells_per_inverse=values[:,1].astype(int).tolist(),
                    fraction_of_full_return_per_inverse=(values[:,1]/(16*256**3)).tolist())
    return info


def compare():
    old, a, gas, x = read_arm('reference')
    new, b, trial, y = read_arm('sparse')
    np.testing.assert_array_equal(x[:,:7], y[:,:7])
    np.testing.assert_array_equal(old['regrids'], new['regrids'])
    np.testing.assert_array_equal(old['steps'], new['steps'])
    np.testing.assert_array_equal(a[:,:3], b[:,:3])
    np.testing.assert_array_equal(gas[:,[0,1,2,22]],trial[:,[0,1,2,22]])
    parent = np.genfromtxt('parent_cells.csv.gz', names=True, delimiter=',')
    tag = np.zeros((256,)*3, dtype=bool)
    tag[tuple(parent[k].astype(int) for k in ('ix','iy','iz'))] = True
    assert tag.sum() == 2015
    traced = tag[tuple(np.floor(x[:,4:7]*256).astype(int).T)]
    groups = []
    for key in np.unique(x[:,:3],axis=0):
        pick = np.all(x[:,:3]==key,axis=1)
        groups.append(dict(step=int(key[0]),generation=int(key[1]),time=key[2],
                           volume=compare_samples(x[pick],y[pick]),
                           target=compare_samples(x[pick & traced],y[pick & traced])))
    for step,time in a[:,:2]:
        assert np.any((x[:,0]==step) & (np.abs(x[:,2]-time)<1e-11))
    for name, stats, fields in [('reference',old,a),('sparse',new,b)]:
        stats.update(profile(name,fields))
        stats['mean_after_first'] = np.mean(stats['coarse_seconds'][1:])
    out = dict(reference=old,sparse=new,fields_identical_at_print_precision=np.array_equal(x,y),
               local_samples=len(x), comparisons=groups, max_absolute_momentum_change=np.max(abs(gas[:,4:7]-trial[:,4:7])),
               max_relative_gas_energy_tagged_change=np.max(abs(trial[:,[3,7,21]]/gas[:,[3,7,21]]-1),axis=0).tolist(),
               peak_relative_global_force_change=np.max(abs(b[:,9]/a[:,9]-1)),
               speedup_with_startup=old['seconds']/new['seconds'],
               speedup_after_first=old['mean_after_first']/new['mean_after_first'])
    Path('comparison.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    np.testing.assert_allclose(trial[:,3:],gas[:,3:],rtol=1e-7,atol=1e-25)
    np.testing.assert_allclose(b[:,9],a[:,9],rtol=1e-7,atol=0)
    for row in groups:
        for k in ('volume','target'):
            assert row[k]['max_force_difference_over_rms'] < 1e-7
            assert row[k]['relative_rms_density'] < 1e-7


if __name__=='__main__':
    if sys.argv[1:] == ['compare']:
        compare()
    else:
        raise ValueError('Expected compare')
