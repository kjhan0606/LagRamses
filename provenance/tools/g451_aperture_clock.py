"""Measure the distribution of gas growth contrasts in fixed G451 apertures."""
import json
from pathlib import Path

import numpy as np


def describe(values):
    quantiles = np.quantile(values, (0.1, 0.5, 0.9))
    return {
        'mean': float(values.mean()),
        'quantiles_10_50_90': quantiles.tolist(),
        'positive': int(np.count_nonzero(values > 0)),
        'zero': int(np.count_nonzero(values == 0)),
        'negative': int(np.count_nonzero(values < 0)),
    }


def main():
    history = json.loads(Path('history.json').read_text())
    clock = json.loads(Path('comparison.json').read_text())
    count = history['parent_centres']
    with np.load('series.npz', allow_pickle=False) as series:
        labels = series['labels'][:count]
        assert len(np.unique(labels)) == count
        stages = ('initial', 'epoch', 'resume', 'extend', 'step621')
        assert history['paired_stages'] == list(stages)
        density = {s+'_'+m: series[s+'_'+m][:count, 0] for s in stages for m in ('l', 'q')}
    covered = np.logical_and.reduce([np.isfinite(values) for values in density.values()])
    np.testing.assert_array_equal(labels[~covered], history['excluded_parent_ids'])
    assert labels[~covered].tolist() == clock['excluded_parent_ids']
    assert int(covered.sum()) == history['included'] == clock['included_apertures']
    for s in stages:
        for m in ('l', 'q'):
            density[s+'_'+m] = density[s+'_'+m][covered]
            np.testing.assert_allclose(density[s+'_'+m].mean(), history['density_history'][s][m+'_mean'],
                                       rtol=0, atol=2e-15)

    lcdm_change = density['step621_l']-density['initial_l']
    q_same_z = density['step621_q']-density['initial_q']
    q_earlier = density['resume_q']-density['initial_q']
    q_later = density['extend_q']-density['initial_q']
    earlier, later = clock['q_bracketing_same_elapsed_time']
    start, stop = (row['proper_myr_since_z99'] for row in (earlier, later))
    elapsed = clock['l']['proper_myr_since_z99']
    weight = (elapsed-start)/(stop-start)
    assert 0 < weight < 1
    np.testing.assert_allclose(weight, clock['q_same_elapsed_time_linear_interpolation']['upper_snapshot_weight'],
                               rtol=0, atol=1e-15)
    q_same_time = q_earlier + weight*(q_later-q_earlier)
    same_z = lcdm_change-q_same_z
    lower, upper = lcdm_change-q_earlier, lcdm_change-q_later
    same_time = lcdm_change-q_same_time
    result = {
        'included_apertures': int(covered.sum()),
        'elapsed_myr': elapsed,
        'bracket_myr': [start, stop],
        'same_redshift': describe(same_z),
        'earlier_q_output': describe(lower),
        'later_q_output': describe(upper),
        'interpolated_q_output': describe(same_time),
        'positive_at_both_q_outputs': int(np.count_nonzero((lower > 0) & (upper > 0))),
        'negative_at_both_q_outputs': int(np.count_nonzero((lower < 0) & (upper < 0))),
    }
    fractional_l = density['step621_l']/density['initial_l']
    fractional_q = density['step621_q']/density['initial_q']
    assert np.count_nonzero(fractional_l > fractional_q) == history['density_history']['step621']['l_growth_above_q']
    reported = clock['lcdm_minus_qumond_change']
    np.testing.assert_allclose(
        [values.mean() for values in (same_z, lower, upper, same_time)],
        [reported['same_redshift'], *reported['at_each_q_time_bracket'],
         reported['same_elapsed_time_linear_interpolation']],
        rtol=0, atol=2e-15)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    assert __debug__
    main()
