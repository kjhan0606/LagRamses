"""Recover the printed QUMOND gas diagnostic from completed updates only."""
import hashlib
import json
from pathlib import Path
import re

import numpy as np

from check_qumond_cosmo_step import records
from g451_thermal import measure, selection


MAIN = re.compile(r" Main step=\s*(\d+) mcons=\s*(\S+) econs=\s*(\S+) "
                  r"epot=\s*(\S+) ekin=\s*(\S+) eint=\s*(\S+)[ \t]*\n")


def audit(run, start, stop, reference, previous):
    # At foutput the code still executes one extra update, repeated at restart.
    # Freeze the input through the named Main step only. No copy of a live log.
    path = run/"rank_0.log"
    raw = path.read_text()
    main = {int(m[1]):m for m in MAIN.finditer(raw) if start < int(m[1]) <= stop}
    assert list(main) == list(range(start+1,stop+1))
    text = raw[:main[stop].end()]
    prefix = text.encode()
    with path.open("rb") as f:
        assert f.read(len(prefix)) == prefix
    printed = np.array([m.groups() for m in main.values()], dtype=float)
    assert np.isfinite(printed).all() and not printed[:,3].any()
    indices = np.arange(start, stop)
    before, final = [records(text, "RAR_GLOBAL_INVENTORY_V1"+name, 34)
                     for name in ("before_native_return","after_native_birth")]
    for table in (before, final):
        np.testing.assert_array_equal(table[:,0], indices)
        assert np.all(table[:,2] == 19) and np.all(table[:,7] > 0) and not table[:,23:].any()
    # Energy in uold_5 is the fifth integral after the identifying columns.
    cold, hot = [records(text, "RAR_GLOBAL_INVENTORY_V2"+name+"_cooling", 36)
                 for name in ("before", "after")]
    for table in (cold, hot):
        np.testing.assert_array_equal(table[:,0], np.repeat(indices, 13))
        np.testing.assert_array_equal(table[:,3], np.tile(np.arange(20,7,-1), len(indices)))
        np.testing.assert_array_equal(table[:,2], np.repeat(final[:,1],13))
        assert (table[:,4] == 19).all()
    np.testing.assert_array_equal(hot[:,:5],cold[:,:5])
    cool = (hot[:,9]-cold[:,9]).reshape(-1,13).sum(1)
    energy = final[:,7]
    gas_error = abs(before[:,7]+cool-energy)/energy
    assert gas_error.max() < 1.e-10
    np.testing.assert_allclose(printed[:,4],energy,rtol=.005,atol=0)
    if not start:
        np.testing.assert_allclose(reference,energy[0],rtol=1.e-10,atol=0)
    predicted = (energy-reference)/(energy+reference)
    print_error = abs(predicted-printed[:,2])
    assert print_error.max() <= .00051
    fields = records(text, "RAR_QUMOND_PUBLICATION_V1", 10)
    assert (fields[:,9]>0).all() and np.max(abs(fields[:,5:7])) <= 1.e-9
    assert np.max(abs(fields[:,7])) <= 1.e-12
    np.testing.assert_array_equal(np.unique(fields[:,0]),indices)
    drift = float(np.max(abs(final[:,3]/previous["mass"]-1)))
    assert drift < 1.e-10
    result = dict(first_update=start, completed_steps=stop-start, endpoint_step=stop,
        z=1/final[-1,1]-1, log=str(path), prefix_bytes=len(prefix),
        prefix_sha256=hashlib.sha256(prefix).hexdigest(), max_mass_drift=drift,
        max_residual=float(np.max(abs(fields[:,5:7]))),
        max_fractional_phantom_imbalance=float(np.max(abs(fields[:,7]))),
        min_rms_acceleration_code=float(fields[:,9].min()), peak_print_error=float(print_error.max()),
        econs_printed=printed[-1,2], econs_reconstructed=predicted[-1],
        energy_code=energy[-1], eint_printed=printed[-1,5],
        change_from_previous=energy[-1]-previous["energy"], net_cooling_heating_code=cool.sum(),
        largest_source_balance_error=float(gas_error.max()))
    return result


def main():
    prior = json.loads(Path("region_history.json").read_text())
    lookup = selection()
    pairs, runs = {}, {}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage, lp, qp = line.split()
        runs[stage] = Path(qp).parents[1]
        data = pairs[stage] = {}
        for m, path in (("l",lp),("q",qp)):
            data[m] = measure(Path(path),lookup,m,prior[stage]["models"][m]["regions"])
            print(stage,m,data[m]["step"],data[m]["box"]["energy_code"],flush=True)
        np.testing.assert_allclose(data["q"]["aexp"], data["l"]["aexp"], rtol=1.e-11)
    Path("paired.json").write_text(json.dumps(pairs,indent=2,allow_nan=False)+"\n")
    reference = pairs["epoch"]["q"]["header"]["const"]
    assert reference > 0
    previous = {"energy": reference, "mass": pairs["epoch"]["q"]["box"]["mass_code"]}
    start = 0
    ledger = {}
    runs["step621"] = Path("current.txt").read_text().strip()
    for stage, run in runs.items():
        stop = pairs[stage]["q"]["step"] if stage in pairs else 493
        data = ledger[stage] = audit(Path(run),start,stop,reference,previous)
        if stage in pairs:
            state = pairs[stage]["q"]
            h = state["header"]
            assert h["const"] == reference and h["epot_tot_old"] == h["epot_tot_int"] == 0
            np.testing.assert_allclose(data["energy_code"],state["box"]["energy_code"],
                                       rtol=1.e-10, atol=0)
            np.testing.assert_allclose(data["z"],state["z"],rtol=1.e-11)
        print(stage, data["endpoint_step"], data["econs_printed"],
              data["econs_reconstructed"], flush=True)
        previous["energy"] = data["energy_code"]
        start = stop
    result = dict(reference_code=reference, intervals=ledger)
    Path("ledger.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
