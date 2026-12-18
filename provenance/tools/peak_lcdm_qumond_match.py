"""Compare early compensated vectors at matched epoch, not galaxy rotation curves."""
import json
from pathlib import Path
import numpy as np


def compare(lcdm, qumond):
    if lcdm.shape != (343, 3) or qumond.shape != lcdm.shape:
        raise ValueError('Unexpected site or component dimensions')
    if not (np.isfinite(lcdm).all() and np.isfinite(qumond).all()):
        raise ValueError('Non-finite field')
    ln, qn = np.linalg.norm(lcdm), np.linalg.norm(qumond)
    if not (ln > 0 and qn > 0):
        raise ValueError('Cannot normalize a zero field')
    return dict(lcdm_rms=float(ln / np.sqrt(len(lcdm))),
                qumond_rms=float(qn / np.sqrt(len(qumond))),
                qumond_over_lcdm=float(qn / ln),
                cosine=float(np.vdot(lcdm, qumond) / (ln * qn)))


def main():
    # Sanity-check the reported vector norm and orientation on a known pair.
    x = np.ones((343, 3))
    test = compare(x, 2*x)
    np.testing.assert_allclose([test['qumond_over_lcdm'], test['cosine']], [2, 1])
    summaries = {k: json.loads(Path(k, 'summary.json').read_text()) for k in ('l', 'q')}
    arrays = {k: np.load(Path(k, 'vectors.npz'), allow_pickle=False) for k in ('l', 'q')}
    l, q = summaries['l'], summaries['q']
    np.testing.assert_allclose(l['epoch'], q['epoch'], rtol=1e-11, atol=0)
    if l['outer_pc'] != 1458 or q['outer_pc'] != 1458:
        raise ValueError('Aperture mismatch')
    np.testing.assert_array_equal(arrays['l']['centres'], arrays['q']['centres'])
    np.testing.assert_allclose(l['dx14_pc']['l14'], q['dx14_pc']['q14'], rtol=1e-7, atol=0)
    results = {}
    for radius in ('365', '729', '1000'):
        row = results[radius] = {}
        for level in ('13', '14'):
            row[level] = compare(arrays['l'][f'l{level}_{radius}'], arrays['q'][f'q{level}_{radius}'])
        row['lcdm_level_difference'] = l['inner_pc'][radius]['l']['relative']
        row['qumond_level_difference'] = q['inner_pc'][radius]['q']['relative']
    print(json.dumps(dict(epoch=l['epoch'], outer_pc=1458, inner_pc=results,
        scope='Overlapping early spatial windows, not rotation curves or galaxy RAR. Models differ in matter, background and initial transfer functions.'),
        indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
