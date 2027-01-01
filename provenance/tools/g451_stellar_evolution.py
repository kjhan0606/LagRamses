"""Reconcile stellar births, yields and black hole growth in the G451 sampling experiment."""
from pathlib import Path
import json
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g451_stellar_ranks import records, star_table
from g451_repack import stored_values


def audit(folder, start):
    logs = [(Path(folder) / f"rank_{i}.log").read_text() for i in range(4)]
    steps = np.arange(start, 8)
    def rows(tag, n, root=False):
        return np.array([row for text in logs[:1 if root else 4] for row in records(text, "RAR_"+tag, n)])

    pub = rows("QUMOND_PUBLICATION_V1", 10, True)
    residual = float(abs(pub[:, 5:7]).max())
    assert residual <= 1e-9 and abs(pub[:, 7]).max() <= 1e-12
    end = rows("GLOBAL_INVENTORY_V1after_native_birth", 34, True)
    np.testing.assert_array_equal(end[:, 0], steps)
    np.testing.assert_array_equal(end[:, [23, 24, 31, 32]], 0)
    np.testing.assert_allclose(end[:, 28], end[:, 29], atol=0, rtol=1e-10)
    birth = rows("STELLAR_BIRTH_V1", 13)
    assert np.isin(birth[:, 0], steps).all() and len(np.unique(birth[:, 3])) == len(birth)
    assert (birth[:, 6] > 0).all() and (birth[:, 8] >= .5*birth[:, 7]).all()
    np.testing.assert_allclose(birth[:, 6], (birth[:, 7]-birth[:, 8])*birth[:, 5], rtol=1e-9)
    tally = [int(np.count_nonzero(birth[:, 0] == k)) for k in steps]
    offset = int(end[0, 25]) - tally[0]
    np.testing.assert_array_equal(offset+np.cumsum(tally), end[:, 25])
    if start == 0:
        assert offset == 0
    feedback = rows("STELLAR_COMMIT_V1", 29)
    elements = rows("STELLAR_ELEMENT_V1", 9).reshape(len(feedback), 11, 9)
    np.testing.assert_array_equal(elements[:, :, :5], np.repeat(feedback[:, None, :5], 11, axis=1))
    np.testing.assert_array_equal(elements[:, :, 5], np.tile(np.arange(1, 12), (len(feedback), 1)))
    np.testing.assert_allclose(elements[:, :, 7], elements[:, :, 8], rtol=1e-8, atol=1e-25)
    np.testing.assert_allclose(elements[:, :, 8], feedback[:, 16:27], rtol=1e-12, atol=1e-25)
    np.testing.assert_allclose(feedback[:, 6], feedback[:, 10], rtol=1e-8, atol=1e-18)
    assert (feedback[:, 10] > 0).any()
    agn = rows("AGN_LOCATION_V1", 23)
    acc = rows("NATIVE_SINK_ACCRETION_V1", 52)
    np.testing.assert_allclose(agn[:, 16].sum(), agn[:, 22].sum(), rtol=1.e-8, atol=1.e-24)
    np.testing.assert_allclose(acc[:, 8], acc[:, 7]*(1-acc[:, 9]), rtol=1.e-10, atol=1.e-30)
    assert agn[:, 16].sum() > 0 and acc[:, 8].sum() > 0
    # Follow the total gas, live stellar and physical sink masses after each birth sweep.
    # Cloud particles sample a sink and must not enter the total a second time.
    loss = [float((acc[acc[:, 0] == k, 7] - acc[acc[:, 0] == k, 8]).sum()) for k in steps]
    corrected = end[:, [3, 26, 29]].sum(axis=1) + np.cumsum(loss)
    drift = float(np.ptp(corrected))
    assert drift < 2.e-11, drift
    summary = dict(steps=steps.tolist(), births=tally, total_stars=int(end[-1, 25]),
                   final_mass_code=dict(gas=end[-1, 3], stars=end[-1, 26], sinks=end[-1, 29]),
                   stellar_commits=len(feedback), element_checks=elements.shape[0]*11,
                   agn_energy_code=float(agn[:, 16].sum()), accreted_net_code=float(acc[:, 8].sum()),
                   max_solver_residual=residual, corrected_mass_range_code=drift)
    return summary, birth[birth[:, 3].argsort()]


def read(arm, number):
    with h5py.File(f"{arm}/output_{number:05d}/data_{number:05d}.h5") as handle:
        stars = star_table(handle["particles"])
        ids = stored_values(handle["particles/identity"])
        assert (ids[handle["particles/ptypep"][:] == 2] < 0).all()
        return stars


def main():
    summaries, births = {}, {}
    for arm in ("original", "continuous", "reference"):
        summaries[arm], births[arm] = audit(arm, 4 if arm == "reference" else 0)
        Path(arm+".json").write_text(json.dumps(summaries[arm], indent=2, allow_nan=False)+"\n")
    first = read("continuous", 1)
    final = read("continuous", 2)
    replay = read("reference", 2)
    ids = lambda b: set(b[:, 3].astype(int))
    full = births["continuous"]
    tail = full[full[:, 0] >= 4]
    assert len(tail) > 0 and set(first) == ids(full[full[:, 0] < 4])
    assert set(final) == set(replay) == ids(full)
    assert set(first).isdisjoint(ids(tail))
    assert set(first) | ids(births["reference"]) == set(final)
    np.testing.assert_array_equal(tail[:, [0, 1, 3, 6]], births["reference"][:, [0, 1, 3, 6]])
    np.testing.assert_array_equal(summaries["continuous"]["births"][4:], summaries["reference"]["births"])
    result = dict(arms=summaries, matched_restart_births=len(tail),
                  restart=json.loads(Path("restart.json").read_text()))
    Path("result.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    assert __debug__
    main()
