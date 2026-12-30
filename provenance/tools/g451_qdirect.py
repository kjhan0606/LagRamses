"""Compare the synchronized 16-to-64 rank G451 restart with two measured controls."""
import json
from pathlib import Path

import numpy as np

from g451_wide import STEP, TAGS, difference, measure


def main():
    trial = measure(64, writer=16)
    trial['writer'] = 16
    Path('measurement.json').write_text(json.dumps(trial, indent=2, allow_nan=False)+'\n')
    report = {}
    for rank in (16, 64):
        ref = json.loads(Path(f'control{rank}.json').read_text())
        assert ref['ranks'] == rank and ref['step'] == trial['step'] == STEP
        a, b = (np.asarray(x['fields']) for x in (ref, trial))
        np.testing.assert_allclose(b[:, :3], a[:, :3], rtol=0, atol=1.e-11)
        assert np.all(a[:, 9] > 0)
        x, y = (np.asarray(x['wide'], dtype=float) for x in (ref, trial))
        assert x.size == y.size == 19
        report[rank] = dict(
            native={tag: difference(ref['native'][tag], trial['native'][tag]) for tag in TAGS},
            wide=difference(x, y), mass_rel=y[0]/x[0]-1, energy_rel=y[4]/x[4]-1,
            tracer_rel=y[-1]/x[-1]-1, max_force_rms_change=max(abs(b[:, 9]/a[:, 9]-1)))
    Path('comparison.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    for pair in report.values():
        assert pair['max_force_rms_change'] <= 1.e-7
        assert not pair['wide']['failed_fields']
        for raw in pair['native'].values():
            # Report loss of relative precision in the native reduction.
            # The independent high precision check covers all three components.
            assert set(raw['failed_fields']) <= {2, 3, 4}
    for raw in trial['original_comparison'].values():
        assert set(raw['failed_fields']) <= {2, 3, 4}


if __name__ == '__main__':
    main()
