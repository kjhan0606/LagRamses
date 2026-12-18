"""Sensitivity of DDO 52 mock classifications to uncertain model centres."""
import csv
import json
from pathlib import Path
import numpy as np
from ddo52_ring_covariance import load_json_verified, TARGET


def read(name):
    return json.loads(Path(name + '.json').read_text())


models = ['qumond', 'nfw_plus_baryons']
score = read('full_ring')
cov = read('covariance')
pairs = read('manifest')['test']
assert [s for s, _ in pairs] == read('plan')['test'] and len(pairs) == 36
assert len(set(s for s, _ in pairs)) == 36
residuals, hashes = [], set()
for seed, path in pairs:
    d = load_json_verified(path)
    c = d['common']
    assert c['seed'] == seed and c['weighting'] == 'natural'
    assert c['radial_kms'] == 0 and c['response'] == 1
    hashes.add(c['noise_sha256'])
    row = []
    for m in models:
        a = d['models'][m]
        assert a['status'] == 'complete' and abs(a['force_dex'] - score['force_dex'][m]) < 1e-11
        row.append(a['estimated_pressure_dex'] - a['force_dex'])
    residuals.append(row)
assert len(hashes) == 36
errors = np.array(residuals)
centre = np.array([score['force_dex'][m] for m in models])
bands = np.array([score['intervals'][m]['bounds_dex'] for m in models])
width = np.diff(bands, axis=1).ravel()/2
np.testing.assert_allclose(bands.mean(axis=1), centre, atol=1e-12)
w = np.array(cov['contrast_weights_log_r'])
np.testing.assert_allclose(cov['radii_arcsec'], TARGET)
np.testing.assert_allclose([w.sum(), w @ np.log10(TARGET)], 0., atol=1e-13)
for i, m in enumerate(models):
    a = cov['model_results'][m]
    np.testing.assert_allclose(errors[:, i].std(ddof=1), np.sqrt(w @ a['covariance_dex2'] @ w))
    np.testing.assert_allclose(errors[:, i].mean(), a['mean_minus_injected_contrast_dex'])


def classify(truth, candidates):
    # A family is accepted if any candidate's shifted band covers the mock.
    counts = []
    for i in range(2):
        obs = truth[i] + errors[:, i, None]
        accepted = [np.any(abs(obs - candidates[:, j]) <= width[j], axis=1) for j in (i, 1-i)]
        own, other = accepted
        counts.extend(int(x.sum()) for x in (own & ~other, other & ~own, own & other, ~(own | other)))
    return counts


baseline = classify(centre, centre[None, :])
assert baseline == [19, 0, 17, 0, 14, 0, 20, 2]
q = {}
for n in (128, 256, 512):
    for a in read(f'native{n}'):
        if a['field'] != 'QUMOND':
            continue
        key = (n, a['map'], a['radius'], a['height'])
        assert key not in q
        q[key] = float(w @ (2*np.log10(a['speed_kms']) - np.log10(TARGET)))
        assert abs(q[key] - a['contrast_dex']) < 1e-11
assert len(q) == 24
cases = {}
with open('native_pairs.csv') as f:
    for a in csv.DictReader(f):
        if a['control'] != 'nfw':
            continue
        key = (int(a['mesh']), a['map'], int(a['R']), int(a['Z']))
        case = key + (float(a['stellar']), float(a['concentration']))
        assert case not in cases
        cases[case] = (q[key], q[key] - float(a['native']))
assert len(cases) == 216
assert abs(np.diff(cases[512,'natural',6,1,0.,0.]).item() - .05359491730974053) < 1e-11
summary = dict(original=baseline, half_width_dex=width.tolist(), samples={})
labels = [m+'_'+k for m in ('Q','N') for k in ('correct','wrong','both','neither')]
with open('counts.csv','w') as f:
    writer = csv.writer(f)
    writer.writerow(['scope','mesh','map','R','Z','stellar','concentration','Q_dex','N_dex']+labels)
    for scope, keys in {
        'natural512':[k for k in cases if k[:2] == (512,'natural')],
        'both512':[k for k in cases if k[0] == 512],
        'fine':[k for k in cases if k[0] >= 256],
        'all':list(cases),
    }.items():
        grid = np.array([cases[k] for k in keys])
        gap = float(grid[:,1].min() - grid[:,0].max())
        entry = dict(settings=len(keys), independent_gap_dex=gap,
                     width_factor_at_contact=gap/float(width.sum()))
        for mode in ('known','unknown'):
            rows = []
            for k, truth in zip(keys,grid):
                counts = classify(truth, grid if mode == 'unknown' else truth[None,:])
                rows.append(counts)
                writer.writerow([scope+'_'+mode,*k,*truth,*counts])
            entry[mode] = {label:[min(v),max(v)] for label,v in zip(labels,zip(*rows))}
        summary['samples'][scope] = entry
Path('summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n')
