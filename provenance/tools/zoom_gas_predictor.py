"""Check every local force and count Krylov iterations with three initial guesses."""
import json
import os
import re
from pathlib import Path

import numpy as np

from peak_delta_pair import fields, records, relative


def failed_transport():
    # The failed invocation can leave a partial MPI log. Restrict this
    # measurement to the first (finest) level and require its complete octs.
    data = np.loadtxt("failed_kick.tsv")
    leaf = data[(data[:,0] == 0) & (data[:,2] == 6)]
    assert len(leaf) == len(np.unique(leaf[:,1])) == 64
    thermal = [leaf[:,i+3]-0.5*np.sum(leaf[:,i:i+3]**2, axis=1)/leaf[:,4] for i in (9,13)]
    before, after = thermal
    np.testing.assert_array_equal(before < 0, after < 0)
    assert int(np.sum(before < 0)) == 4
    np.testing.assert_allclose(before, after, atol=1.e-16, rtol=0.)
    return dict(cells=leaf[before<0,1].astype(int).tolist(), minimum_before=before.min(),
                minimum_after=after.min(), max_abs_change=np.abs(before-after).max())


def compare():
    steps = int(re.search(r"nstepmax=(\d+)", Path("effective.nml").read_text())[1])
    sample = Path("sample.txt").read_text().strip()
    ranks = int(os.environ["SLURM_NTASKS"])
    bad = failed_transport() if Path("failed_kick.tsv").exists() else None
    paths = [Path(mode) for mode in ("original", "remap", "history")]
    logs = [(path/"rank_0.log").read_text() for path in paths]
    pubs = [records(log, "RAR_QUMOND_PUBLICATION_V1", 10) for log in logs]
    events = [records(log, "RAR_QUMOND_MPI_REGRID_V1", 4) for log in logs]
    for ledger, regrids in zip(pubs, events):
        assert np.isfinite(ledger).all() and ledger[-1,0] == steps-1
        np.testing.assert_array_equal(ledger[:,:3], pubs[0][:,:3])
        np.testing.assert_array_equal(regrids, events[0])
        assert np.max(np.abs(ledger[:,5:7])) <= 1.e-9
    assert len(events[0]) and np.any(events[0][:,2] != events[0][:,3])
    for log in logs[:2]:
        assert "RAR_QUMOND_REGRID_SECANT_V1" not in log
    saved = records(logs[2], "RAR_QUMOND_REGRID_GAS_HISTORY_V1", 2)
    used = records(logs[2], "RAR_QUMOND_REGRID_SECANT_V1", 4)
    for step, time, prior, ratio in used:
        assert 0 < ratio <= 2 and time > prior
        assert np.any((saved[:,0] == step-1) & (np.abs(saved[:,1]-prior) < 1.e-11))
    live = np.zeros(steps, dtype=int)
    for rank in range(ranks):
        log = (paths[2]/f"rank_{rank}.log").read_text()
        roster = records(log, "RAR_NATIVE_STELLAR_ROSTER_V1", 6)
        np.testing.assert_array_equal(roster[:,0], np.arange(steps))
        live += roster[:,3].astype(int)
    if sample in ("early", "stars"):
        assert len(events[0]) > 1
        assert (live[-1] > 0) == (sample == "stars")
    for step, _ in saved:
        assert live[int(step)] == 0
    if sample == "stars":
        assert live[0] > 0 and len(used) == len(saved) == 0
    rows = []
    for i, publication in enumerate(pubs[0]):
        reference = fields(paths[0], i, ranks=ranks)
        assert len(reference) == publication[2]
        volume = reference[:,5]**3
        np.testing.assert_allclose(volume.sum(), 1., rtol=1.e-12, atol=0)
        row = dict(step=int(publication[0]), time=publication[1], leaves=len(reference),
                   iterations=[int(p[i,3:5].sum()) for p in pubs])
        ref_force = reference[:,10:13]
        scale = np.sqrt(np.sum(volume[:,None]*ref_force**2))
        for path in paths[1:]:
            values = fields(path, i, ranks=ranks)
            np.testing.assert_array_equal(reference[:,1:6], values[:,1:6])
            diff = np.linalg.norm(values[:,10:13]-ref_force, axis=1)
            row[path.name] = dict(force_l2=relative(ref_force, values[:,10:13], volume),
                                  max_force_error_over_rms=float(diff.max()/scale),
                                  density_l2=relative(reference[:,6:7], values[:,6:7], volume))
        rows.append(row)
    report = dict(sample=sample, live_particles_by_step=live.tolist(), failed_transport=bad, steps=steps, order=[p.name for p in paths], iterations=[int(p[:,3:5].sum()) for p in pubs],
                  max_residual=[float(p[:,5:7].max()) for p in pubs],
                  regrids=len(events[0]), saved=saved.tolist(), used=used.tolist(),
                  maxima={p.name:{k:max(row[p.name][k] for row in rows) for k in rows[0][p.name]}
                          for p in paths[1:]}, publications=rows)
    print(json.dumps(report, indent=2, allow_nan=False))
    if sample != "stars":
        assert len(used)>0
    for peak in report["maxima"].values():
        assert peak["force_l2"] < 1.e-6 and peak["density_l2"] < 1.e-7


if __name__ == "__main__":
    compare()
