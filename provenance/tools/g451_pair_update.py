"""Analyse new G451 outputs without rereading older HDF5 data."""
from concurrent.futures import ThreadPoolExecutor
import os
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

import g451_birth_conditions as birth
import g451_box_expansion as volume
import g451_centre_rings as rings
import g451_energy_audit as energy
import g451_expansion as expansion
import g451_pair_eta as eta
import g451_radial_flow as flow
import g451_region_history as region
import g451_sf_coverage as coverage
import g451_thermal as thermal


def previous_mass(stage, ids, cells, masks, initial):
    """Use one mass per registered base cell from the preceding common epoch."""
    ref = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    np.testing.assert_array_equal(ref["parent_id"], ids)
    np.testing.assert_array_equal(np.column_stack([ref[d] for d in ("ix", "iy", "iz")]), cells)
    np.testing.assert_array_equal(ref["intersection"], masks["intersection"])
    for model in ("l", "q"):
        np.testing.assert_array_equal(ref[model+"_initial"], initial[model])
    prior = {"extend": "resume", "step621": "extend", "z39": "step621",
             "z29": "z39", "z24": "z29", "z19": "z24", "z14": "z19", "z9": "z14", "z7": "z9", "z4": "z7",
             "z3": "z4", "z2": "z3", "z1": "z2", "z0": "z1"}[stage]
    if stage.startswith("z"):
        ref = np.genfromtxt("preceding.csv.gz", delimiter=",", names=True)
        np.testing.assert_array_equal(ref["parent_id"], ids)
    result = {m:ref[m+"_"+prior] for m in ("l", "q")}
    assert all(np.all(np.isfinite(v) & (v > 0)) for v in result.values())
    return prior, result


def check_energy(path, stage, measured):
    """Match the gas inventory to the QUMOND log at a periodic output."""
    pairs = json.loads(Path("paired.json").read_text())
    ledger = json.loads(Path("ledger.json").read_text())
    prior = pairs[{"extend":"resume", "step621":"extend"}[stage]]["q"]
    ref = ledger["reference_code"]
    header = measured["header"]
    assert header["const"] == ref and header["epot_tot_old"] == header["epot_tot_int"] == 0
    log = energy.audit(path.parents[1], prior["step"], measured["step"], ref,
                       dict(mass=pairs["epoch"]["q"]["box"]["mass_code"],
                            energy=prior["box"]["energy_code"]))
    np.testing.assert_allclose(log["energy_code"], measured["box"]["energy_code"], rtol=1e-10, atol=0)
    np.testing.assert_allclose(log["z"], measured["z"], rtol=1e-11, atol=0)
    earlier = ledger["intervals"][stage]
    assert log["log"] == earlier["log"] and log["endpoint_step"] >= earlier["endpoint_step"]
    with Path(log["log"]).open("rb") as f:
        assert hashlib.sha256(f.read(earlier["prefix_bytes"])).hexdigest() == earlier["prefix_sha256"]
    if stage == "extend":
        for key in ("prefix_sha256", "econs_reconstructed", "max_residual"):
            compare(log[key], earlier[key])
    return log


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
    next_z = {"extend": (49, 39), "step621": (39, 29), "z39": (29,), "z29": (24,),
              "z24": (19,), "z19": (), "z14": (9,), "z9": (), "z7": (), "z4": (),
              "z3": (), "z2": (), "z1": (0,), "z0": ()}[stage]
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


def fixed_sites(stage, paths, models, speeds, all_cells):
    """Keep both original sites fixed even if the densest gas moves elsewhere."""
    coverage.test()
    expansion.check()
    centres,sites = expansion.regions()
    archived = expansion.read("expansion.json")
    prior = expansion.read("coverage.json")
    census = expansion.read("census.json")
    anchors = census["anchor_xyz"]
    assert all(anchors[name] == xyz for name,xyz in centres.items())
    assert (census["radius"],census["cells"],census["centres"]) == (
        volume.RADIUS,volume.COUNT,int(np.prod(expansion.SHAPE)))
    expected = census["epochs"].get(stage,{})
    maps, box = {}, {}
    assert centres == archived["centres"]
    assert set(archived["epochs"].get(stage,{})) == set(prior.get(stage,{}))
    rates = {}
    for m,path in paths.items():
        model = models[m]
        row = all_cells[m]
        if m in prior.get(stage,{}):
            compare(row,prior[stage][m])
        if m not in speeds:
            # Limit these early gas diagnostics to pre-stellar outputs.
            continue
        grid = expansion.evolved_grid(path, m, row, model)
        rate = expansion.evolved_sites(grid, sites, row, model)
        bulk = np.linalg.norm(rate["sites"]["trace"]["bulk_kms"])
        np.testing.assert_allclose(bulk,speeds[m]["full"]["bulk_kms"],rtol=1.e-10,atol=1.e-12)
        if m in archived["epochs"].get(stage,{}):
            compare(rate,archived["epochs"][stage][m])
        rates[m] = rate
        # Reuse the mass and momentum from this checkpoint. Only compact
        # statistics survive the comparison, never another copy of a map.
        maps[m], box[m] = volume.measure_box(*grid[1:], rate, anchors)
        del grid
        box[m]["anchors"] = volume.detail(maps[m],anchors)
        if m in expected:
            # The single-epoch analysis does not reopen the initial grids.
            ref = {k:v for k,v in expected[m].items()
                   if k not in ("initial_D_r","initial_density_r")}
            compare(box[m],ref)
        print(stage,m,"dense leaves",row["cuts"]["dense"],"D at G and P",
              *[rate["sites"][key]["proper_over_H"] for key in ("g451_4","q_parent_4")],
              "minimum D across box",box[m]["D"]["minimum"],flush=True)
    if set(maps) == {"l","q"}:
        box["paired"] = volume.compare(maps["l"],maps["q"])
        if "paired" in expected:
            compare(box["paired"],expected["paired"])
    return dict(centres=centres, expansion=rates, coverage=all_cells,
                volume=dict(radius=volume.RADIUS,cells=volume.COUNT,
                            centres=census["centres"],anchor_xyz=anchors,results=box))


def by_model(paths, measure):
    """Use exactly two independent readers only in the dedicated epoch allocation."""
    if os.environ.get("G451_PAIR_WORKERS") == "2":
        if os.environ.get("SLURM_CPUS_PER_TASK") != "2" or set(paths) != {"l","q"}:
            raise ValueError("Two-model reader requires both inputs and two CPUs")
        with ThreadPoolExecutor(max_workers=2) as pool:
            calls = {m: pool.submit(measure, m, path) for m, path in paths.items()}
            return {m: job.result() for m,job in calls.items()}
    return {m: measure(m, path) for m,path in paths.items()}


def main():
    birth.test()
    flow.test_integral()
    stage, lp, qp = Path("snapshots.txt").read_text().split()
    single = lp == "q_only"
    if single and stage != "step621":
        raise ValueError("Unexpected single output")
    paths = {"q":Path(qp)} if single else {"l":Path(lp), "q":Path(qp)}
    ids, cells, masks, initial = region.registration()
    prior, last = previous_mass(stage, ids, cells, masks, initial)
    thermal_lookup = thermal.selection()
    lookup = np.full((256,)*3, -1, dtype=np.int32)
    lookup[tuple(cells.T)] = np.arange(len(ids))
    models, conditions, rates = {}, {}, {}
    all_cells, refinement = {}, {}
    sample, speeds = {}, {}
    def scan(m, path):
        summary = json.loads((path.parents[1]/"summary.json").read_text())
        assert summary["model"] == m and summary["checkpoint_bytes"] == path.stat().st_size
        rate = timing(path, summary, stage)
        mass, tag, data = region.measure(path, m, ids, masks, lookup, coverage_ic_level=12)
        # The archived history uses JSON object keys for integer AMR levels.
        counts = data["tagged_leaves_by_level"]
        assert all(isinstance(level, int) for level in counts)
        data["tagged_leaves_by_level"] = {str(level): n for level, n in counts.items()}
        data["sinks"] = summary["sinks"]
        evidence = path.parents[1]/"population.json"
        if evidence.exists() or stage in ('z19', 'z14', 'z9', 'z7', 'z4', 'z3', 'z2', 'z1', 'z0'):
            from g451_population import stellar_budget
            audit = json.loads(evidence.read_text())
            policy = json.loads((path.parents[1]/"policy.json").read_text())
            before = audit['before']
            if policy.get('route') == 'early64':
                assert stage == 'z29' and before['ranks'] == policy['writer_ranks']
                assert before['step'] == policy['start_step'] and before['aexp'] == policy['start_aexp']
                assert before['sink_serial'] == before['species']['clouds'] == 0
                assert not any(before['inventory'][key] for key in (
                    'active_stars', 'cumulative_births', 'sinks', 'nonzero_particle_epochs'))
            else:
                assert before == policy['population'][m]
            assert audit['after']['ranks'] == policy['reader_ranks']
            assert audit['after']['step'] == summary['step'] and audit['after']['aexp'] == summary['aexp']
            assert all(summary[k] == v for k, v in audit['after']['inventory'].items())
            data["stellar_budget"] = stellar_budget(path, audit)
        for name in ("full", "intersection"):
            select = masks[name]
            row = region.stats(mass[select], initial[m][select], last[m][select])
            row["fraction_tagged"] = float(tag[select].sum()/mass[select].sum())
            data[name] = row
        condition = birth.measure(path, m, data)
        coverage.verify_region(path, m, data, condition)
        census = data.pop("birth_coverage")
        refined = data.pop("gas_refinement")
        speed = None
        if not any(data[k] for k in ("births","active_stars","sinks")):
            speed = thermal.measure(path, thermal_lookup, m, data)
        return rate, mass, data, condition, census, refined, speed

    for m, result in by_model(paths, scan).items():
        rates[m], sample[m], models[m], conditions[m], all_cells[m], refinement[m], speed = result
        if speed is not None:
            speeds[m] = speed
        print(stage, m, "elapsed time, gas mass and star formation checked", flush=True)
    if not single:
        np.testing.assert_allclose(models["l"]["aexp"], models["q"]["aexp"], rtol=1.e-11, atol=0)
        for key in ("event_msun", "nism_cm3", "required_mass_nh_cm3"):
            np.testing.assert_allclose(conditions["l"][key], conditions["q"][key], rtol=1.e-6, atol=0)
    if stage.startswith("z"):
        np.testing.assert_allclose(models["q"]["aexp"], 1/(1+int(stage[1:])), rtol=1.e-11, atol=0)
    else:
        assert models["q"]["step"] == {"extend": 480, "step621": 621}[stage]
    centres = by_model(paths, lambda m,path: rings.centred_profiles(
        path, m, models, own_only=single, allow_unresolved=stage in ("z4","z3","z2","z1","z0")))
    spheres = by_model(paths, lambda m,path: flow.measure(
        path, stage, m, {stage:centres}, {stage:{"models":models}}, own_only=single))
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
        compare(speeds, json.loads(Path("paired.json").read_text())[stage])
        registered = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
        for m in sample:
            np.testing.assert_array_equal(sample[m], registered[m+"_extend"])
    measured["prestellar_gas"] = speeds
    measured["fixed_sites"] = fixed_sites(stage, paths, models, speeds, all_cells)
    measured["gas_refinement"] = refinement
    if "q" in speeds and stage in ("extend", "step621"):
        measured["qumond_energy"] = check_energy(paths["q"], stage, speeds["q"])
    with gzip.open("sample.csv.gz", "xt", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["parent_id"]+[m+"_"+stage for m in paths])
        writer.writerows(zip(ids, *(sample[m] for m in paths), strict=True))
    rows = [r for model in centres.values() for p in model["profiles"].values() for r in p["rings"]]
    below = [abs(r["vphi_kms"]) < min(r["sigma_phi_kms"], r["vr_rms_kms"]) for r in rows]
    report = dict(stage=stage, preceding_stage=prior, z=1/models["q"]["aexp"]-1, models=models, timings=rates,
                  scope="q_only" if single else "pair", rings=len(rows), below_both=int(sum(below)))
    if single:
        assert set(models) == set(spheres) == set(conditions) == {"q"}
        assert "l" not in spheres["q"] and "partner_full" not in centres["q"]["selections"]
    for name, value in (("measurements",measured), ("report",report)):
        with open(name+".json", "x") as out:
            json.dump(value, out, allow_nan=False, indent=2)
            out.write("\n")


if __name__ == "__main__":
    main()
