"""Test one native 8 to 32 rank G451 update against two independent restart paths."""
import json
from pathlib import Path
import re

import numpy as np
from check_qumond_cosmo_step import records


def read_inventory(log):
    log = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*', 'RAR_GLOBAL_INVENTORY_V1', log)
    rows = {}
    for phase in ('before_agn', 'after_agn', 'before_cooling', 'after_cooling'):
        values = records(log, 'RAR_GLOBAL_INVENTORY_V1' + phase, 33)
        row, = values[values[:, 0] == 572]
        assert np.isfinite(row).all() and row[2] == 18
        assert min(row[3], row[7], row[20], row[21], row[23]) > 0
        assert row[22] == 51_043_042 and not row[24:29].any() and not row[30:].any()
        assert row[29] >= 0 and row[29].is_integer()
        if phase.endswith('_agn'):
            assert re.search(r'RAR_MERGED_AGN_INVENTORY_V1\s+' + phase + r'\s+572\b', log)
            assert row[29] == 0
        rows[phase] = row
    np.testing.assert_array_equal(rows['before_cooling'][21:], rows['after_cooling'][21:])
    return rows


def main():
    log = Path('rank_0.log').read_text()
    np.testing.assert_array_equal(records(log, 'RAR_LCDM_REPARTITION_V1', 2), [[8, 32]])
    np.testing.assert_array_equal(records(log, 'RAR_LCDM_PRIMORDIAL_RESTART_TEST_V1', 2), [[32, 572]])
    for marker in ('HDF5: grid-balanced Hilbert bound_key rebuilt for ncpu=',
                   'Particle redistribution done.', 'Variable-ncpu restart block done, entering time step',
                   'HDF5 AMR restore done.', 'HDF5 hydro restore done.', 'HDF5 poisson restore done.',
                   'HDF5 particle restore done.'):
        assert marker in log, marker
    native = read_inventory(log)
    result = dict(step=572, writer=8, reader=32, native={k: v.tolist() for k, v in native.items()})
    checks = []
    for key, path in [('original8', 'reference.txt'), ('repacked32', 'history32.log')]:
        control = read_inventory(Path(path).read_text())
        result[key] = {}
        for phase, row in native.items():
            ref = control[phase]
            # Slot walks after list merging are layout dependent. See g451_scale.lcdm_visit_check.
            cols = [i for i in range(3, 33) if i != 29 or phase.endswith('_agn')]
            result[key][phase] = dict(gas_mass_rel=row[3]/ref[3]-1, energy_rel=row[7]/ref[7]-1,
                                      tracer_rel=row[20]/ref[20]-1, repeat_delta=row[29]-ref[29],
                                      max_abs_delta=max(abs(row[cols]-ref[cols])))
            checks.append((row, ref, cols))
    Path('comparison.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    for row, ref, cols in checks:
        np.testing.assert_array_equal(row[[0, 2, 21, 22]], ref[[0, 2, 21, 22]])
        np.testing.assert_allclose(row[1], ref[1], rtol=1.e-11, atol=0)
        np.testing.assert_allclose(row[cols], ref[cols], rtol=1.e-7, atol=1.e-25)


if __name__ == '__main__':
    main()
