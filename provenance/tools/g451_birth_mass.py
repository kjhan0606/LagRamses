"""Measure the stellar mass formed in cells unable to supply a coarser event."""
import hashlib
import json
import math
from pathlib import Path
import sys

import h5py

from g451_birth_conditions import fields
from g451_population import require, snapshot


def donor_sample(lines, *, start, end, quantum, birth_level, last_level, coarse_factor, mass_unit):
    """Apply the 50 per cent depletion cap to the gas immediately before each accepted draw."""
    require(0 <= start < end and 0 < birth_level <= last_level and coarse_factor in (1, 8)
            and math.isfinite(quantum) and quantum > 0 and math.isfinite(mass_unit) and mass_unit > 0,
            "invalid stellar sampling policy")
    rows = {}
    for line in lines:
        if not line.lstrip().startswith("RAR_STELLAR_BIRTH_V1 "):
            continue
        tokens = line.split()
        require(len(tokens) == 14, "incomplete stellar donor record")
        step, level, cell, star = map(int, tokens[1:5])
        if step < start or step == end:
            continue
        require(step < end and birth_level <= level <= last_level and cell > 0
                and star > 0 and star not in rows, "invalid or repeated stellar donor")
        when, volume, mass, before, after, *gas = [float(t.replace("D", "E")) for t in tokens[5:]]
        require(all(math.isfinite(v) for v in (when, volume, mass, before, after, *gas))
                and volume == 8.**(-level) and mass > 0 and 0 < after < before, "invalid donor state")
        # One particle can represent several accepted events. The log records the combined mass.
        number = round(mass / quantum)
        require(number >= 1 and math.isclose(number * quantum, mass, rel_tol=2.e-13),
                "non-integral number of birth events")
        available = .5 * before * volume
        require(mass <= available and math.isclose(before - mass / volume, after, rel_tol=2.e-13),
                "birth mass exceeds cap or differs from removed gas")
        rows[star] = (step, when, mass, number, available / quantum, available < coarse_factor * quantum)
    ids = sorted(rows)
    excluded = [key for key in ids if rows[key][-1]]
    total = math.fsum(rows[i][2] for i in ids)
    low = math.fsum(rows[i][2] for i in excluded)
    return rows, dict(particles=len(ids), events=sum(rows[i][3] for i in ids),
                      event_mass_msun=quantum*mass_unit, birth_mass_msun=total*mass_unit,
                      comparison_event_mass_msun=coarse_factor*quantum*mass_unit,
                      minimum_half_cell_mass_over_event=min((rows[i][4] for i in ids), default=None),
                      combined_particles=sum(rows[i][3] > 1 for i in ids),
                      particles_below_comparison_floor=len(excluded),
                      birth_mass_below_comparison_floor_msun=low*mass_unit,
                      fraction_of_birth_mass_below_floor=low/total if total else None,
                      excluded_ids_sha256=hashlib.sha256(json.dumps(excluded).encode()).hexdigest())


def measure(path, folder, audit, budget, initial_level, *, control=False):
    """The small control uses an artificial eightfold mass change at fixed cell volume."""
    config = fields(folder / "effective.nml", {"rar_birth_level", "levelmax", "m_star", "f_w", "boxlen"})
    low, high = int(config["rar_birth_level"]), int(config["levelmax"])
    values = [float(config[key].replace("d", "e")) for key in ("m_star", "f_w", "boxlen")]
    require(values == [.1, 0., 1.], "unexpected stellar mass, loading or box length")
    require((initial_level, low, high) in ([(5, 5, 10)] if control else [(12, 20, 20), (13, 20, 20)]),
            "unexpected G451 mesh")
    with h5py.File(path) as f:
        h = f["header"].attrs
        sph, ob, om = (h[k].item() for k in ("mass_sph", "omega_b", "omega_m"))
        require(math.isclose(sph, (ob/om)*8.**(-initial_level), rel_tol=1.e-7),
                "unexpected initial gas mass")
        require(h["nlevelmax"].item() == high and h["boxlen"].item() == 1., "inconsistent mesh header")
    before, after = audit["before"], audit["after"]

    def records():
        for rank in range(after["ranks"]):
            with (folder / f"rank_{rank}.log").open() as stream:
                yield from stream

    rows, report = donor_sample(records(), start=before["step"], end=after["step"], quantum=values[0]*sph,
                                birth_level=low, last_level=high, coarse_factor=8 if control or initial_level == 13 else 1,
                                mass_unit=budget["code_mass_msun"])
    require(report["particles"] == audit["new_stars"]
            and math.isclose(report["birth_mass_msun"], budget["birth_mass_msun"], rel_tol=2.e-7),
            "donors disagree with the stellar mass budget")
    report.update(scope="accepted stellar births in this interval across the whole box",
                  initial_level=initial_level, comparison="eightfold_control" if control else "L12")
    return rows, report


def controls(root, branch):
    from g451_population import stellar_budget, transition
    result = {}
    common = root / ("l13" if branch == "fallback" else branch) / "b"
    checks = {}
    for mode in ("continuous", "restart"):
        start = common / ("through" if mode == "continuous" else "cut")
        run = common / "through" if mode == "continuous" else root / branch / "b/resume"
        first = start / "output_00001/data_00001.h5"
        last = run / "output_00002/data_00002.h5"
        audit = transition(first, last, 0, 4, run, continuous=mode == "continuous")
        budget = stellar_budget(last, audit)
        rows, report = measure(last, run, audit, budget, 5, control=True)
        old = snapshot(first, 0, 4)[1]
        final = snapshot(last, 0, 4)[1]
        require(set(rows) == set(final["id"]) - set(old["id"]) and len(rows) == 32,
                "unexpected control identities")
        checks[mode] = rows
        result.setdefault(branch, {})[mode] = report
    for i, record in checks["continuous"].items():
        other = checks["restart"][i]
        require(record[:4] == other[:4] and record[-1] == other[-1]
                and math.isclose(record[4], other[4], rel_tol=1.e-7), "restart changed donor comparison")
    return result


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=3) as workers:
        tasks = [workers.submit(controls, Path(sys.argv[1]), key) for key in ("l13", "l12", "fallback")]
        result = {key: item for task in tasks for key, item in task.result().items()}
    print(json.dumps(result, indent=2, allow_nan=False))
