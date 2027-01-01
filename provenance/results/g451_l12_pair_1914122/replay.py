"""Read the common-input L12 production logs without opening simulation arrays."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "g451_l12_start_1914121"
sys.path.insert(0, str(PREVIOUS))
from audit import CLOCK, FAIL, JOBS, group, inventory, live, records, report, sealed


def read_ranks(run, previous):
    expected = {f"rank_{i}.log" for i in range(16)}
    assert {path.name for path in run.glob("rank_*.log")} == expected
    prefix = {}
    for name in sorted(expected):
        with (run/name).open("rb") as stream:
            length = previous[name]["bytes"] if previous else stream.seek(0, 2)
            assert 0 < length <= 32 * 1024**2
            stream.seek(0)
            block = stream.read(length)
        block = block[:block.rfind(b"\n")+1]
        if FAIL.search(block) or block.count(b"RAR_EMPTY_PIC_GRAFIC_V1") != 1:
            raise ValueError("Invalid QUMOND rank " + name)
        prefix[name] = dict(bytes=len(block), sha256=hashlib.sha256(block).hexdigest())
        if name == "rank_0.log":
            text = block.decode()
    if previous is not None:
        assert prefix == previous
    return text, prefix


def qumond(text, ref):
    clocks = list(CLOCK.finditer(text))
    assert len(clocks) > 1
    text = text[:clocks[-1].end()]
    gas = inventory(text, "q")
    n = len(gas)
    assert n == len(clocks) and all(x["a"] < y["a"] for x,y in zip(gas,gas[1:]))
    assert all(ref["q"]["common_l12"][k] == v for k,v in gas[0].items())
    end = records(text, "RAR_GLOBAL_INVENTORY_V1after_native_birth", 34)
    np.testing.assert_array_equal(end[:, 23:], 0.)  # no particles or sinks
    fields = records(text, "RAR_QUMOND_PUBLICATION_V1", 10)
    index = np.arange(n)
    np.testing.assert_array_equal(fields[:, 0], np.r_[0, np.repeat(index, 2)])
    np.testing.assert_array_equal(fields[1:, 2], np.repeat(end[:, 22], 2))
    assert (fields[:, 9] > 0).all()
    residual = np.max(abs(fields[:, 5:7]))
    imbalance = np.max(abs(fields[:, 7]))
    assert residual <= 1.e-9 and imbalance <= 1.e-12
    before, after = [records(text, "RAR_GLOBAL_INVENTORY_V2"+x+"_cooling", 36)
                     for x in ("before", "after")]
    np.testing.assert_array_equal(before[:, :5], after[:, :5])
    # V2 contains a box sum at the entry and exit of each level.
    # Match the clock at which the force was published and each scale factor.
    np.testing.assert_array_equal(before[:, 0], np.repeat(index, 13))
    np.testing.assert_array_equal(before[:, 1], np.repeat(fields[1::2, 1], 13))
    np.testing.assert_array_equal(fields[1::2, 1], fields[2::2, 1])
    np.testing.assert_array_equal(before[:, 2], np.repeat(end[:, 1], 13))
    np.testing.assert_array_equal(before[:, 3], np.tile(np.arange(20, 7, -1), n))
    np.testing.assert_array_equal(before[:, 4], 19)
    left, right = (table[:, 5:].reshape(n, 13, -1) for table in (before, after))
    np.testing.assert_allclose(left[:, 1:], right[:, :-1], rtol=1.e-11, atol=1.e-21)
    np.testing.assert_allclose(right[:, -1], end[:, 3:], rtol=1.e-11, atol=1.e-21)
    delta = (right - left)[:, :, 4]  # uold_5, includes kinetic energy
    changed = sorted(set(before[(delta != 0.).ravel(), 3].astype(int).tolist()))
    assert changed == list(range(8, 13))
    gas_drift = np.max(abs(end[:, 3]/end[0, 3]-1))
    tracer_drift = np.max(abs(end[:, 21]/end[0, 21]-1))
    assert max(gas_drift, tracer_drift) < 1.e-10
    return dict(first=gas[0], last=gas[-1], completed=n, field_records=len(fields),
                max_solver_residual=residual, max_fractional_phantom_imbalance=imbalance,
                max_gas_drift=gas_drift, max_tracer_drift=tracer_drift,
                cdm=int(end[:,23].max()), stars=int(end[:,25].max()), sinks=int(end[:,33].max()),
                cooling_pairs=len(before), levels_with_energy_change=changed,
                seconds=[float(c[1]) for c in clocks])


def matched(root, previous=None):
    assert __debug__
    start = json.loads(sealed(PREVIOUS, "inventory.json", "checksums.sha256"))
    assert report(root, start["production_l12_l"]["prefixes"]) == start
    lcdm = live(root/"g451_l12_epoch_l_1914121", root/JOBS["l"][1],
                previous["l"]["prefixes"] if previous else None)
    assert lcdm["first"] == start["production_l12_l"]["first"]
    assert max(lcdm["max_tracer_drift"], lcdm["max_gas_drift"]) < 1.e-10
    run = root/"g451_l12_epoch_q_1914122"
    parent = root/JOBS["q"][1]
    assert not (run/"FAILED").exists()
    policy = json.loads(sealed(run, "policy.json", "inputs.sha256"))
    assert policy["namelist"] == str(run/"effective.nml")
    assert policy["reader_gate"] == "1914116" and policy["ranks"] == 16
    assert policy["expected_dumps"] == 1 and policy["expected_backups"] == 0
    assert policy["scheduled_aout"] == lcdm["target"] == policy["matched_aexp"]
    deck = sealed(run, "effective.nml", "inputs.sha256")
    expected = sealed(parent, "effective.nml").replace(b" nstepmax=1\n", b" nstepmax=1024\n")
    assert deck == expected.replace(b" aout=1.1\n", b" aout=0.011699877790578905\n match_aout=.true.\n")
    assert group(deck.decode(), "run_params")["use_mond"] == ".true."
    for name in ("reader_fields.sha256", "ramses_final3d", "runtime.sh"):
        assert sealed(run, name, "inputs.sha256") == sealed(parent, name, "inputs.sha256")
    for link in ("ssp", *(f"ic{i}" for i in range(8, 13))):
        assert (run/link).resolve(strict=True) == (parent/link).resolve(strict=True)
    text, prefix = read_ranks(run, previous["q"]["prefixes"] if previous else None)
    assert text.count("IC/namelist omega_b consistent:") == 5
    for marker in ("Stellar feedback mode: channel_resolved", "Phase 0 stellar enrichment enabled",
                   "Cooling method: original (RAMSES solve_cooling)", "RAR_BIRTH_MASK slot=19"):
        assert marker in text
    q = qumond(text, start)
    q.update(prefixes=prefix, namelist_sha256=hashlib.sha256(deck).hexdigest())
    return dict(l=lcdm, q=q, target=lcdm["target"], inputs="g451_l12_start_1914121/inventory.json")


if __name__ == "__main__":
    old = json.loads(Path(sys.argv[2]).read_text()) if len(sys.argv) == 3 else None
    result = matched(Path(sys.argv[1]), old)
    if old is not None:
        assert result == old
    print(json.dumps(result, indent=2, allow_nan=False))
