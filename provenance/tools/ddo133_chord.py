"""Diagnostic projection along the measured change in halo forcing history."""
import csv
from pathlib import Path
import numpy as np

root = Path('provenance/results')
static = root/'ddo133_static_1754744/products'


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with open(path, 'w', newline='') as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def key(r):
    return int(r['view']), float(r['width']), r['exchange'], int(r['myr'])


with np.load(static/'endpoints.npz') as src:
    rings, beams, stationary = (src[k] for k in ('rings', 'beams', 'coeff'))
assert stationary.shape == (80, 3, 2, 6)
reference = {}
for parent, law in [('shellbeam_1754629', 'q'), ('quadrupole_1754656', '4')]:
    folder = root/('ddo133_'+parent)/'products'
    audit = read(folder/'audit.csv')
    with np.load(folder/'centroids.npz') as src:
        np.testing.assert_array_equal(rings, src['rings'])
        np.testing.assert_array_equal(beams, src['beams'])
        data = src['coeff'].reshape(-1, 3, 2, 6)
    assert len(audit) == len(data)
    for row, signal in zip(audit, data):
        if row['law'] == law and int(row['myr']) in (60, 120):
            index = law, key(row)
            assert index not in reference
            reference[index] = signal
assert len(reference) == 144
X = np.column_stack((np.ones(6), np.log(rings/132)))
P = np.eye(6)-X@np.linalg.pinv(X)
matches = {(key(r), r['beam'], r['metric']): r for r in read(static/'matches.csv')}
assert len(matches) == 648
rows = []
metrics = dict(third=lambda a:a[1:], local=lambda a:a@P,
               local_first=lambda a:a[:1]@P, local_third=lambda a:a[1:]@P)
audit = read(static/'audit.csv')
assert len(audit) == len(stationary)
for r, signal in zip(audit, stationary):
    k = key(r)
    q, rot = [reference[law, k] for law in ('q', '4')]
    if float(r['omega']):
        np.testing.assert_allclose(signal, rot, atol=1e-10, rtol=0)
        continue
    for j, beam in enumerate(beams):
        for metric, select in metrics.items():
            resid = select(q[j]-rot[j])
            delta = select(signal[j]-rot[j])
            norm = np.linalg.norm
            if metric in ('third', 'local'):
                expected = matches[k, beam, metric]
                np.testing.assert_allclose([norm(resid), norm(resid-delta)],
                    [float(expected[x]) for x in ('rotating','stationary')], atol=1e-12, rtol=0)
            assert norm(delta)>1e-10 and norm(resid)>1e-10
            # A single real coefficient preserves the coupling of cosine and sine.
            t = np.vdot(delta, resid).real/norm(delta)**2
            perp = resid-t*delta
            assert abs(np.vdot(delta, perp).real)<1e-11
            constrained = norm(resid-np.clip(t,0,1)*delta)
            best = min(norm(resid), norm(resid-delta))
            assert norm(perp)<=constrained+1e-12 and constrained<=best+1e-12
            rows.append(dict(beam=beam,myr=k[3],metric=metric,view=k[0],width=k[1],
                exchange=k[2],coefficient=t,rotating=norm(resid)/np.sqrt(6),
                stationary=norm(resid-delta)/np.sqrt(6),orthogonal=norm(perp)/np.sqrt(6),
                segment=constrained/np.sqrt(6),fraction=norm(perp)/norm(resid),
                segment_gain=1-constrained/best))
summary = []
for b in beams:
    for age in (60,120):
        for m in metrics:
            g = [r for r in rows if (r['beam'],r['myr'],r['metric'])==(b,age,m)]
            assert len(g)==len({(r['view'],r['width'],r['exchange']) for r in g})==36
            summary.append(dict(beam=b,myr=age,metric=m,
                interior=sum(0<r['coefficient']<1 for r in g),
                min_fraction=min(r['fraction'] for r in g),
                max_gain=max(r['segment_gain'] for r in g),
                **{f:np.median([r[f] for r in g]) for f in
                   ('rotating','stationary','orthogonal','segment','fraction')}))
write(Path('summary.csv'),summary)
write(Path('cases.csv'),rows)
