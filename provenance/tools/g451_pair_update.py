"""Analyse one complete G451 output pair without rereading older HDF5 data."""
import json
from pathlib import Path

import numpy as np

import g451_birth_conditions as birth
import g451_centre_rings as rings
import g451_pair_eta as eta
import g451_radial_flow as flow
import g451_region_history as region


def timing(path, summary, stage):
    """Use the measured clock only through the saved epoch, omitting replay work."""
    run = path.parents[1]
    info = path.with_name("info_"+path.stem[-5:]+".txt")
    model = summary["model"]
    key = b"after_cooling" if model == "l" else b"after_native_birth"
    # The inventory for update k gives a at k+1. RAMSES prints the cumulative
    # clock after the inventory and before the fine-step announcement for k+1.
    records = {}
    with (run/"rank_0.log").open("rb") as stream:
        current = None
        for line in stream:
            if b"RAR_GLOBAL_INVENTORY_V1"+key in line:
                if current is not None:
                    raise ValueError("Missing wall clock")
                _, step, a, *_ = line.split()
                current = (int(step)+1, float(a))
            stamp = eta.CLOCK.search(line)
            if stamp and current is not None:
                k, a = current
                if k in records:
                    raise ValueError("Duplicate integration step")
                records[k] = a, float(stamp[1])
                current = None
    stop = summary["step"]
    np.testing.assert_allclose(records[stop][0], summary["aexp"], rtol=1.e-11, atol=0)
    ref = eta.estimate(run, info, summary)
    windows = {}
    # Report only the two planned outputs following the current pair.
    next_z = {"extend": (49, 39), "step621": (39, 29), "z39": (29,)}[stage]
    for n in (4, 12):
        seq = np.array([records[k] for k in range(stop-n-1, stop+1)])
        if not np.all(np.diff(seq, axis=0) > 0):
            raise ValueError("Nonmonotonic scale factor or clock")
        seconds = np.diff(seq[:,1])
        delta = np.diff(np.log(seq[:,0]))
        baseline = ref["windows"][n]
        np.testing.assert_allclose(np.median(seconds[1:]), baseline["median_seconds_per_step"],
                                   rtol=1.e-12)
        # Exclude the last increment for the log(a) rate. Matching the
        # requested output can shorten the final step considerably.
        change = float(delta[:-1].mean())
        future = {}
        for z in next_z:
            if model == "l":
                updates = int(np.ceil(np.log(1/((1+z)*summary["aexp"]))/change))
                hours = updates*seconds[1:].mean()/3600
            elif z == 49:
                updates = 621-stop
                hours = updates*seconds[1:].mean()/3600
            else:
                hours = baseline["remaining_run_hours"][z]
                updates = int(np.ceil(3600*hours/seconds[1:].mean()))
            assert updates > 0 and hours > 0
            future[str(z)] = dict(approx_updates=updates, run_hours=float(hours))
        windows[str(n)] = dict(seconds_per_step=float(seconds[1:].mean()),
            mean_dln_a_before_final=change, final_dln_a=float(delta[-1]), forecast=future)
    return windows


def compare(actual, archived):
    if isinstance(archived, dict):
        assert actual.keys() == archived.keys()
        for key, value in archived.items():
            compare(actual[key], value)
    elif isinstance(archived, list):
        for a, b in zip(actual, archived, strict=True):
            compare(a, b)
    elif isinstance(archived, float):
        np.testing.assert_allclose(actual, archived, rtol=1.e-11, atol=1.e-25)
    else:
        assert actual == archived


def main():
    birth.test()
    flow.test_integral()
    stage, lp, qp = Path("snapshots.txt").read_text().split()
    paths = {"l": Path(lp), "q": Path(qp)}
    ids, cells, masks, initial = region.registration()
    lookup = np.full((256,)*3, -1, dtype=np.int32)
    lookup[tuple(cells.T)] = np.arange(len(ids))
    models, conditions, rates = {}, {}, {}
    for m, path in paths.items():
        summary = json.loads((path.parents[1]/"summary.json").read_text())
        assert summary["model"] == m and summary["checkpoint_bytes"] == path.stat().st_size
        rates[m] = timing(path, summary, stage)
        mass, _, data = region.measure(path, m, ids, masks, lookup)
        # The archived history uses JSON object keys for integer AMR levels.
        counts = data["tagged_leaves_by_level"]
        assert all(isinstance(level, int) for level in counts)
        data["tagged_leaves_by_level"] = {str(level): n for level, n in counts.items()}
        models[m] = data
        data["sinks"] = summary["sinks"]
        for name in ("full", "intersection"):
            select = masks[name]
            data[name] = dict(density_over_mean=float(mass[select].mean()),
                change_since_z99=float(mass[select].sum()/initial[m][select].sum()-1))
        conditions[m] = birth.measure(path, m, data)
        print(stage, m, "elapsed time, gas mass and star formation checked", flush=True)
    np.testing.assert_allclose(models["l"]["aexp"], models["q"]["aexp"], rtol=1.e-11, atol=0)
    if stage == "z39":
        np.testing.assert_allclose(models["q"]["aexp"], 1/40, rtol=1.e-11, atol=0)
    else:
        assert models["q"]["step"] == {"extend": 480, "step621": 621}[stage]
    for key in ("event_msun", "nism_cm3", "required_mass_nh_cm3"):
        np.testing.assert_allclose(conditions["l"][key], conditions["q"][key], rtol=1.e-6, atol=0)
    centres = {m:rings.centred_profiles(path, m, models) for m,path in paths.items()}
    spheres = {m:flow.measure(path, stage, m, {stage:centres}, {stage:{"models":models}})
               for m, path in paths.items()}
    measured = dict(conditions=conditions, centre_rings=centres, spheres=spheres)
    if stage == "extend":
        # Replay the last completed pair through independent archived checks.
        for key, value in measured.items():
            compare(json.loads(json.dumps(value)), json.loads(Path(key+".json").read_text())[stage])
        old = json.loads(Path("region_history.json").read_text())[stage]["models"]
        for m, data in models.items():
            for key in ("aexp", "step", "peaks", "Myr_since_z99", "births", "active_stars"):
                compare(data[key], old[m][key])
            for name in ("full", "intersection"):
                for field, value in data[name].items():
                    compare(value, old[m]["regions"][name][field])
        print("Reproduced archived region, stellar, ring and sphere results", flush=True)
    rows = [r for model in centres.values() for p in model["profiles"].values() for r in p["rings"]]
    below = [abs(r["vphi_kms"]) < min(r["sigma_phi_kms"], r["vr_rms_kms"]) for r in rows]
    report = dict(stage=stage, z=1/models["q"]["aexp"]-1, models=models, timings=rates,
                  rings=len(rows), below_both=int(sum(below)))
    for name, value in (("measurements",measured), ("report",report)):
        with open(name+".json", "x") as out:
            json.dump(value, out, allow_nan=False, indent=2)
            out.write("\n")


if __name__ == "__main__":
    main()
