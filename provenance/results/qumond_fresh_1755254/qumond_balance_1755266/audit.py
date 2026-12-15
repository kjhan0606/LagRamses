"""Independent checks of the saved 1755254 physical and cloud inventories."""
import json
from pathlib import Path
import sys
import numpy as np

parent = Path('/gpfs/kjhan/RAR_QUMOND/runs/qumond_fresh_1755163')
sys.path.insert(0, str(parent/'tests'))
from check_qumond_cosmo_step import records


def measure(name):
    log = (parent/name/'run.log').read_text()
    steps = np.arange(8)
    close = np.testing.assert_allclose

    def snapshot(tag, expected_steps=steps):
        a = records(log, 'RAR_GLOBAL_INVENTORY_V1'+tag, 33)
        np.testing.assert_array_equal(a[:, 0], expected_steps)
        np.testing.assert_array_equal(a[:, 2], 18)
        np.testing.assert_array_equal(a[:, [22, 23, 30, 31]], 0)
        close(a[:, 27], a[:, 28], rtol=1e-10, atol=0)
        return a

    # A search runs only while the fresh mode is active and the roster is empty.
    window = steps[:{'seed': 3, 'empty': 8, 'original/prior': 0}[name]]
    pre = snapshot('before_native_seed', window)
    post = snapshot('after_native_seed', window)
    before = snapshot('before_native_return')
    end = snapshot('after_native_birth')
    born = np.zeros(8)
    born[window] = post[:, 28]-pre[:, 28]
    close(pre[:, 3]-post[:, 3], born[window], atol=4e-15, rtol=0)
    if name == 'seed':
        np.testing.assert_array_equal(np.flatnonzero(born), [2])
        close(pre[2, 9:11]-post[2, 9:11], born[2]*np.array([.75, .25]),
              atol=4e-15, rtol=0)
        np.testing.assert_array_equal(pre[2, 11:21], 0)
        np.testing.assert_array_equal(post[2, 11:21], 0)
    else:
        np.testing.assert_array_equal(born, 0)
    event = records(log, 'RAR_NATIVE_SINK_ACCRETION_V1', 50)
    gross = np.array([event[event[:, 0] == i, 7].sum() for i in steps])
    close(end[:, 28]-before[:, 28]-born, .9*gross, rtol=1e-8, atol=1e-21)
    if name == 'seed':
        np.testing.assert_array_equal(np.flatnonzero(gross), steps[3:])
    expected = np.full(8, 1e-8 if name == 'original/prior' else 0.) + np.cumsum(born+.9*gross)
    close(end[:, 28], expected, rtol=1e-11, atol=0)
    np.testing.assert_array_equal(end[:, 32], expected > 0)
    src = records(log, 'RAR_NATIVE_SINK_SOURCE_V1', 7)
    masses = np.r_[before[0, 28], np.column_stack((before[:, 28], expected)).ravel()]
    np.testing.assert_array_equal(src[:, 0], np.r_[0, steps.repeat(2)])
    np.testing.assert_array_equal(src[:, 2], masses > 0)
    close(src[:, 4], masses, atol=0, rtol=1e-11)
    close(src[:, 5], masses, atol=0, rtol=1e-11)
    total = end[:, 3]+end[:, 25]+end[:, 28]+.1*gross.cumsum()
    initial = before[0, 3]+before[0, 25]+before[0, 28]
    close(total, initial, atol=1e-12, rtol=0)
    return dict(initial=initial, max_drift=float(max(abs(total-initial))),
                radiation=.1*gross.sum(), final_bh=expected[-1],
                source_count=len(src), max_source_error=float(max(abs(src[:, 5]-masses))),
                stars_before_seed=before[2, 24], seed_mass=born[2])


print(json.dumps({name: measure(name) for name in ('original/prior', 'empty', 'seed')},
                 indent=2, allow_nan=False))
