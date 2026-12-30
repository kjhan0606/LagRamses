"""Compare all solved potentials, phantom densities and accelerations by leaf ID."""
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np

from qumond_mpi import write_model, small, large

CASES = {'native': (1, 3, 4), 'gas64': (1, 4)}
NAMES = ('newton_potential', 'qumond_potential', 'phantom', 'gx', 'gy', 'gz')


def prepare():
    for label, ranks in CASES.items():
        for nr in ranks:
            write_model(label, nr, full=True)


def read(mode, label, nr, count):
    fields = np.empty((count, 13))
    seen = np.zeros(count, dtype=np.int64)
    residuals = []
    seconds = []
    for rank in range(nr):
        root = Path(mode)/f'{label}.{nr}.{rank}'
        with Path(str(root)+'.out').open('rb') as f:
            n = int(np.fromfile(f, '<i4', 1)[0])
            assert 0 < n <= count
            ids = np.fromfile(f, '<i4', n).astype(np.int64)-1
            assert ids.min() >= 0 and ids.max() < count
            np.add.at(seen, ids, 1)
            fields[ids] = np.fromfile(f, '<f8').reshape(n, 13)
        m = json.loads(Path(str(root)+'.metrics').read_text())
        assert m['leaves'] == n
        residuals.extend([m['residual_newton'], m['residual_qumond']])
        seconds.append(m['seconds'])
    assert np.all(seen == 1) and np.isfinite(fields).all()
    assert np.isfinite(residuals).all() and min(residuals) >= 0 and max(residuals) <= 1e-10
    log = (Path(mode)/f'{label}.{nr}.log').read_text()
    marker = re.findall(r'RAR_QUMOND_SPARSE_FFT_V1\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)', log)
    stats = dict(peak_residual=max(residuals), max_seconds=max(seconds),
                 fields_sha256=hashlib.sha256(fields.tobytes()).hexdigest())
    if mode == 'sparse':
        assert len(marker) == 2*nr, (nr,len(marker))
        n, requested, provided, slab = np.array(marker, dtype=np.int64).T
        assert np.all(n == n[0]) and slab.sum() == 2*n[0]**3
        assert requested.sum() == provided.sum() and requested.sum() >= slab.sum()
        assert np.all(requested <= n**3)
        stats.update(base=int(n[0]), requested_per_solve=int(requested.sum()//2),
                     fraction_of_full_return=float(requested.sum()/(nr*slab.sum())))
    else:
        assert not marker
    return fields, stats


def relative(a,b):
    peaks = np.max(np.abs(b), axis=0)
    return np.max(np.abs(a-b),axis=0)/np.maximum(peaks, np.finfo(float).tiny)


def compare():
    report = {}
    for label, ranks in CASES.items():
        data, _, _ = (small if label=='native' else large)()
        ref, stats = read('dense', label, 1, len(data))
        if label=='gas64':
            txt = Path("native/publication.txt").read_text().split()
            rms = np.sqrt((data[:,4]**3) @ np.sum(ref[:,10:13]**2,axis=1))
            stats['rms_relative_to_native'] = float(abs(rms/float(txt[-1])-1))
            assert int(txt[3])==len(data) and stats['rms_relative_to_native'] < 2e-7
        else:
            source = np.loadtxt("native/leaf.tsv")
            assert max(relative(ref[:,4:7],-source[:,10:13])) < 1e-11
            assert relative(ref[:,2],data[:,8]) < 1e-11
        report[label] = dict(leaves=len(data), single=stats)
        for nr in ranks[1:]:
            dense, baseline = read('dense', label, nr, len(data))
            sparse, trial = read('sparse', label, nr, len(data))
            for a in (dense,sparse):
                error = relative(a,ref)
                assert max(error[:7]) < 2e-12 and max(error[7:]) < 5e-8, error
                weights = data[:,4]**3
                assert max(abs(weights@a[:,:3])/(weights@abs(a[:,:3]))) < 2e-13
            change = relative(sparse[:,7:],dense[:,7:])
            assert max(change) < 1e-10, change
            assert np.array_equal(dense[:,:7], sparse[:,:7])
            report[label][str(nr)] = dict(dense=baseline, sparse=trial, peak_scaled_error=dict(zip(NAMES,change)),
                                          worst_solved_vs_single=max(relative(sparse[:,7:],ref[:,7:])))
            if label=='gas64':
                assert trial['fraction_of_full_return'] < 0.5
    Path('fields.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    {'prepare':prepare, 'compare':compare}[sys.argv[1]]()
