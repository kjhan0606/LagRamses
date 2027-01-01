"""Measure changes of the volume-weighted gradient norm across G451 remeshing."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import hashlib
import json

import numpy as np

from check_qumond_cosmo_step import records
from g451_energy_audit import audit


def changes(pub, begin, end, grid, start, stop):
    """Match one gravity update, one regrid and one refresh per update."""
    steps = np.arange(start, stop)
    if not len(steps) or pub.shape != (1+3*len(steps),10):
        raise ValueError('Unexpected number of field records')
    for table in (pub, begin, end, grid):
        if not np.isfinite(table).all():
            raise ValueError('Nonfinite log entry')
    np.testing.assert_array_equal(begin[:,0], np.arange(start,stop+1))
    np.testing.assert_array_equal(pub[:,0], np.r_[start,np.repeat(steps,3)])
    for table in (end,grid):
        np.testing.assert_array_equal(table[:,0], steps)
    opening, old, new, refresh = pub[:-1:3], pub[1::3], pub[2::3], pub[3::3]
    # A refresh carries the completed step's label even when the next step
    # begins at that same time. Use both the mesh and the time to join records.
    close = dict(rtol=0., atol=2e-12)
    np.testing.assert_allclose(begin[:-1,1], end[:,1], **close)
    np.testing.assert_allclose(begin[1:,1], end[:,2], **close)
    np.testing.assert_allclose(end[:,2]-end[:,1],end[:,3], **close)
    np.testing.assert_allclose(begin[:-1,2],end[:,3], **close)
    np.testing.assert_allclose(opening[:,1], end[:,1], **close)
    np.testing.assert_array_equal(opening[:,2], begin[:-1,4])
    for table in (old,new,refresh,grid):
        np.testing.assert_allclose(table[:,1], end[:,2], **close)
    np.testing.assert_array_equal(old[:,2],opening[:,2])
    np.testing.assert_array_equal(grid[:,2],old[:,2])
    for table in (new,refresh):
        np.testing.assert_array_equal(table[:,2],grid[:,3])
        np.testing.assert_array_equal(table[:,2],begin[1:,4])
    if np.any(pub[:,9] <= 0) or np.any(end[:,3] <= 0):
        raise ValueError('Invalid field norm or time interval')
    def metric(before,after):
        diff = after[:,9]/before[:,9]-1
        at = int(np.argmax(abs(diff)))
        return dict(max_abs_fraction=float(abs(diff[at])), label=int(steps[at]),
                    median_abs_fraction=float(np.median(abs(diff))),
                    sum_abs_log_change=float(np.sum(abs(np.log1p(diff)))))
    return dict(first=pub[0].tolist(), last=pub[-1].tolist(),
                time_advance=metric(opening,old), regrid=metric(old,new),
                refresh=metric(new,refresh),
                changed_leaf_counts=int(np.count_nonzero(grid[:,2]!=grid[:,3])))


def measure(args):
    folder, start, stop, reference, previous = args
    gas = audit(Path(folder), start, stop, reference, previous)
    with open(gas['log'],'rb') as f:
        chunk = f.read(gas['prefix_bytes'])
    if hashlib.sha256(chunk).hexdigest() != gas['prefix_sha256']:
        raise ValueError('Log prefix changed')
    log = chunk.decode()
    tables = [records(log, 'RAR_QUMOND_'+tag+'_V1', width) for tag,width in
              [('PUBLICATION',10),('EVOLVE_BEGIN',5),('EVOLVE_END',5),('MPI_REGRID',4)]]
    return dict(gas=gas, field=changes(*tables,start,stop))


def main():
    history = json.loads(Path('measurements.json').read_text())
    ledger = history['qumond_energy']
    assert ledger['endpoint_step']==621
    before = history['prestellar_gas']['q']['box']
    reference = json.loads(Path('ledger.json').read_text())['reference_code']
    prior = dict(mass=before['mass_code'],energy=ledger['energy_code'])
    with ProcessPoolExecutor(max_workers=2) as pool:
        a,b = pool.map(measure, [('z39',621,779,reference,prior),('z29',779,826,reference,prior)])
    # Both workers start from the certified 621 reference. Report only
    # the change since the previous segment for the second record.
    b['gas']['change_from_previous'] = b['gas']['energy_code']-a['gas']['energy_code']
    last, first = a['field']['last'],b['field']['first']
    assert last[0]==778 and first[0]==779 and last[1:3]==first[1:3]
    assert first[2]==48640530
    np.testing.assert_allclose(a['gas']['z'],39.,atol=1.e-10,rtol=0)
    np.testing.assert_allclose(b['gas']['z'],36.24351646605618,atol=1.e-10,rtol=0)
    return dict(before_restart=a, after_restart=b, restart_relative_norm_change=first[9]/last[9]-1)


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    print(json.dumps(main(), indent=2, allow_nan=False))
