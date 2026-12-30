"""Compare an overlapping QUMOND update on two MPI layouts before the first stars."""
from decimal import Decimal, localcontext
import filecmp
from pathlib import Path
import re

import numpy as np

from check_qumond_cosmo_step import records


def wide_sum(root, ranks, step):
    """Read all 19 volume integrals before stellar return without rounding rank sums."""
    assert set(root.glob('rank_*.log')) == {root/f'rank_{r}.log' for r in range(ranks)}
    with localcontext() as ctx:
        ctx.prec = 64
        total = [Decimal(0)] * 19
        for rank in range(ranks):
            with (root/f'rank_{rank}.log').open() as stream:
                row, = [line.split('RAR_RETURN_WIDE_V1', 1)[1].split() for line in stream
                        if 'RAR_RETURN_WIDE_V1' in line and
                        re.search(rf'RAR_RETURN_WIDE_V1\s+before_native_return\s+\d+\s+{step}\s', line)]
            assert len(row) == 22 and row[:3] == ['before_native_return', str(rank+1), str(step)]
            for k, token in enumerate(row[3:]):
                value = Decimal(token.replace('D', 'E'))
                assert value.is_finite()
                total[k] += value
    return np.asarray(total, dtype=float)


def compare_replay(reference, trial, path, writer, reader, step, old, new):
    """The parent lacks wide sums. Tie its native inventory to a same-layout replay first."""
    assert not reference.samefile(trial)
    for name in ('ramses_final3d', 'effective.nml'):
        assert filecmp.cmp(reference/name, trial/name, shallow=False)
    path = Path(path)
    switches = []
    for root, preserve in ((reference, '1'), (trial, '0')):
        assert (root/path.parent.name/path.name).samefile(path)
        settings = [s for s in (root/'runtime.txt').read_text().splitlines() if s.startswith('RAR_')]
        settings.remove('RAR_HDF5_PRESERVE_HILBERT='+preserve)
        switches.append(sorted(settings))
        assert 'Run completed' in (root/'rank_0.log').read_text()
    assert switches[0] == switches[1]
    assert old[2] == new[2] == 19 and not old[23:].any() and not new[23:].any()
    np.testing.assert_array_equal(old[22:], new[22:])
    np.testing.assert_allclose(old[:4], new[:4], rtol=1.e-7, atol=1.e-25)
    np.testing.assert_allclose(old[7:], new[7:], rtol=1.e-7, atol=1.e-25)
    # Match the actual time step as well as the state at the input checkpoint.
    clocks = []
    integrals = []
    for root, ranks in ((reference, writer), (trial, reader)):
        text = (root/'rank_0.log').read_text()
        row = records(text, 'RAR_QUMOND_EVOLVE_END_V1', 5)[0]
        assert row[0] == step
        clocks.append(row)
        integrals.append(wide_sum(root, ranks, step))
    np.testing.assert_allclose(*clocks, rtol=1.e-10, atol=1.e-13)
    a, b = integrals
    assert np.isfinite(integrals).all() and min(a[0], b[0], a[4], b[4]) > 0
    np.testing.assert_allclose(a, b, rtol=1.e-7, atol=1.e-25)
    scalar = np.r_[0, 4:19]
    for raw, wide in ((old, a), (new, b)):
        np.testing.assert_allclose(raw[scalar+3], wide[scalar], rtol=1.e-7, atol=1.e-25)
        # Allow cancellation only for the three signed momentum sums.
        # Also limit the absolute discrepancy against a physical momentum scale.
        scale = np.sqrt(2 * wide[0] * wide[4])
        assert np.linalg.norm(raw[4:7]-wide[1:4])/scale < 1.e-12
    return dict(reference=str(reference.resolve()), step=step, fields=len(a),
                ordinary_failed_components=(1+np.flatnonzero(
                    ~np.isclose(old[4:7], new[4:7], rtol=1.e-7, atol=1.e-25))).tolist(),
                native_momentum_difference=(new[4:7]-old[4:7]).tolist(),
                wide_momentum_difference=(b[1:4]-a[1:4]).tolist(),
                wide_reference=a.tolist(), wide_trial=b.tolist())
