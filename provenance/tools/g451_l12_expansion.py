"""Does the gas around G451 expand differently in two sets of L12 initial conditions?

Use identical comoving positions. An aperture selects the gas there at one
instant. It does not follow individual gas elements or define a galaxy.
"""
from concurrent.futures import ProcessPoolExecutor
import json
import math
from pathlib import Path

import h5py
import numpy as np

from g451_expansion import N, measure, read, regions, restrict
from lcdm_g434_trace_density import grid, traced
from ramses_snapshot_units import M_PER_KPC, expansion_rate_kms_per_kpc, physical_units
from zoom_paired_ages import read_info

EPOCH = 0.011699877790578905
RUNS = {"l": "1914121", "q": "1914122"}
RADII = (2, 4, 8)
SITES = ("g451", "q_parent")


def mass_change(initial, final):
    initial, final = (np.asarray(x, float) for x in (initial, final))
    if (initial.ndim != 1 or not initial.size or initial.shape != final.shape
            or not all(np.all(np.isfinite(x) & (x > 0)) for x in (initial, final))):
        raise ValueError("Invalid parent masses")
    return dict(cells=len(initial), initial_mean=float(initial.mean()), final_mean=float(final.mean()),
                fractional_change=float(final.sum()/initial.sum()-1),
                gaining=int(np.sum(final > initial)), losing=int(np.sum(final < initial)),
                unchanged=int(np.sum(final == initial)))


def mass_comparison(old_ic, old_epoch, new_ic, new_epoch):
    original, common = mass_change(old_ic, old_epoch), mass_change(new_ic, new_epoch)
    if original["cells"] != common["cells"]:
        raise ValueError("Unequal selections")
    first, second = np.sign(np.subtract(old_epoch, old_ic)), np.sign(np.subtract(new_epoch, new_ic))
    return dict(original=original, common=common, reversed=int(np.sum(first*second < 0)),
                both_gained=int(np.sum((first > 0) & (second > 0))),
                both_lost=int(np.sum((first < 0) & (second < 0))),
                change_in_fraction=common["fractional_change"]-original["fractional_change"])


def contrast(original, common):
    """QUMOND minus LCDM at a fixed site and epoch for each IC hierarchy."""
    if not all(math.isfinite(x) for pair in (original, common) for x in pair.values()):
        raise ValueError("Invalid measurement")
    old, new = (p["q"]-p["l"] for p in (original, common))
    return dict(original=old, common=new, difference=new-old,
                absolute_difference_over_original=abs((new-old)/old) if old else None,
                same_strict_order=bool(old*new > 0))


def rates(row, name):
    local = row["sites"][name]
    d = local["proper_over_H"]
    base = local["fundamental_peculiar_over_H"]
    rest = local["residual_peculiar_over_H"]
    np.testing.assert_allclose(d, 1+base+rest, atol=5.e-13, rtol=0)
    return dict(D=d, proper_rate_kms_kpc=d*row["H_kms_kpc"],
                fundamental=base, remainder=rest, density=local["mean_over_cosmic"])


def compare_sites(old, new):
    sites = {}
    for model in RUNS:
        for pair in (old, new):
            row = pair[model]
            if not math.isclose(row["aexp"], EPOCH, rel_tol=1.e-11):
                raise ValueError("Different epochs")
        for key in ("cell_kpc", "H_kms_kpc"):
            np.testing.assert_allclose(new[model][key], old[model][key], rtol=1.e-11, atol=0)
    for name in ["trace"]+[f"{s}_{r}" for s in SITES for r in RADII]:
        if len({p[m]["sites"][name]["cells"] for p in (old, new) for m in RUNS}) != 1:
            raise ValueError("Different apertures")
        pairs = [{m: rates(p[m], name) for m in RUNS} for p in (old, new)]
        sites[name] = {key: contrast(*({m: p[m][key] for m in RUNS} for p in pairs))
                       for key in pairs[0]["l"]}
    # Opposite strict signs in both setups. The apertures are nested and correlated.
    order = {}
    for r in RADII:
        flags = {}
        for key in ("D", "proper_rate_kms_kpc"):
            a, b = [sites[f"{s}_{r}"][key] for s in SITES]
            flags[key] = bool(a["same_strict_order"] and b["same_strict_order"]
                              and a["original"]*b["original"] < 0)
        order[r] = flags
    return sites, order

def seed_mass(field, model, xyz):
    om = .315 if model == "l" else .0493017
    density, start = grid(field/"ic_deltab", 99, 12, omega_m=om)
    mask, offset = grid(field/"ic_pvar_00001", 99, 12, omega_m=om)
    np.testing.assert_array_equal(start, offset)
    delta = traced(mask, density, start, xyz)
    ref = read(f"initial_{model}.json")["fields"]["ic_deltab"]
    np.testing.assert_allclose([delta.mean(), delta.std()],
                               [ref["candidate_mean"], ref["candidate_rms_about_mean"]],
                               rtol=1.e-9, atol=1.e-14)
    if delta.shape != (2015, 4096) or delta.min() < -.9:
        raise ValueError("Check tracer coverage or the initial gas density floor")
    return (1.+delta).mean(axis=1)


def measurement(model, run, field, sites):
    start = seed_mass(field, model, sites["trace"])
    snapshot = run/"output_00001/data_00001.h5"
    state = read(run/"summary.json")
    info = read_info(snapshot.with_name("info_00001.txt"))
    assert state["model"] == model and state["checkpoint_bytes"] == snapshot.stat().st_size
    assert all(state[k] == 0 for k in ("active_stars", "cumulative_births", "sinks"))
    assert (state["particles"] > 0 if model == "l" else state["particles"] == 0)
    with h5py.File(snapshot, "r") as f:
        h = f["header"].attrs
        n = h["nstep_coarse"].item()
        assert n == info["nstep_coarse"] == state["step"]
        if model == "q":
            assert h["qumond_force_enabled"].item() == 1 and h["qumond_source_generation"].item() == n
        assert [h[k].item() for k in ("levelmin", "nlevelmax", "nboundary", "boxlen")] == [8, 20, 0, 1]
        a,h0,om,ob,box = [h[k].item() for k in ("aexp", "h0", "omega_m", "omega_b", "boxlen_ini")]
        np.testing.assert_allclose([a, a, a, h0, om],
                                   [EPOCH, state["aexp"], info["aexp"], info["H0"], info["omega_m"]],
                                   rtol=1.e-11, atol=0)
        np.testing.assert_allclose([box, h0, om, ob],
                                   [25., 67.36, .315 if model == "l" else .0493017, .0493017],
                                   rtol=1.e-6, atol=0)
        data = restrict(f, state)
    units = physical_units(snapshot, a, box, h0, om)
    H = expansion_rate_kms_per_kpc(a, h0, om, info["omega_l"], info["omega_k"])
    data[1:] /= data[0]
    data[1:] *= units.box_kpc*M_PER_KPC/units.time_seconds/1000
    data[0] *= om/ob
    end = data[(0, *sites["trace"].T)]
    row = measure(data, sites, units.box_kpc/N, H)
    return dict(job=RUNS[model], aexp=a, step=n, **row), start, end


def check_positions(phase, shift, cells):
    if (phase["identical_cells"] != N**3 or phase["reference_origin"] != phase["candidate_origin"]
            or phase["reference_origin"] != [-x for x in shift]):
        raise ValueError("Different base-grid origins or noise fields")
    if (len(cells) != 2015 or not np.all(np.diff(cells["parent_id"]) > 0)
            or not np.isin(cells["intersection"], [0, 1]).all() or cells["intersection"].sum() != 175):
        raise ValueError("Unexpected G451 parent selection")


def main(inputs):
    centres, sites = regions()
    ref = read("expansion.json")
    phase = read("phase_prefix.json")["8"]
    assert centres == ref["centres"]
    table = np.genfromtxt("parent_cells.csv.gz", names=True, delimiter=",")
    check_positions(phase, read("seed.json")["shift_xyz"], table)
    old = ref["epochs"]["epoch"]
    new, mass = {}, {}
    columns = {"parent_id": table["parent_id"].astype(int)}
    with ProcessPoolExecutor(max_workers=2) as pool:
        jobs = {m: pool.submit(measurement, m, *inputs[m], sites) for m in RUNS}
        for m in RUNS:
            new[m], start, end = jobs[m].result()
            before, after = table[f"{m}_initial"], table[f"{m}_epoch"]
            np.testing.assert_allclose(before.mean()-1, read(f"initial_{m}.json")["fields"]["ic_deltab"]["reference_mean"],
                                       rtol=1.e-7, atol=1.e-12)
            np.testing.assert_allclose([after.mean(), end.mean()],
                                       [row[m]["sites"]["trace"]["mean_over_cosmic"] for row in (old, new)],
                                       rtol=1.e-11, atol=0)
            for name, mask in (("trace", np.ones(len(table), bool)), ("intersection", table["intersection"] == 1)):
                mass.setdefault(name, {})[m] = mass_comparison(before[mask], after[mask], start[mask], end[mask])
            columns[m+"_initial"], columns[m+"_epoch"] = start, end
    np.savetxt("gas.csv", np.column_stack(list(columns.values())), delimiter=",",
               fmt=["%d"]+["%.17g"]*4, header=",".join(columns), comments="")
    diff, ordering = compare_sites(old, new)
    result = dict(aexp=EPOCH, centres=centres, original=old, common=new, registered_mass=mass,
                  q_minus_l=diff, opposite_site_order_in_both_setups=ordering,
                  scope="The same comoving positions in one volume. Initial inputs and run configuration "
                        "can both change. The models also differ in the background and matter content.")
    Path("comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    rows = [line.split() for line in Path("paths.txt").read_text().splitlines()]
    assert [m for m,_,_ in rows] == list(RUNS)
    for m, run, field in rows:
        assert Path(run).name == f"g451_l12_epoch_{m}_{RUNS[m]}"
        assert Path(field).parts[-4:] == ("g451_l13_ic_pair_1912083", m, "ics", "level_012")
    main({m: (Path(p), Path(f)) for m,p,f in rows})
