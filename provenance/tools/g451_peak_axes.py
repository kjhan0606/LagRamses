"""Cross the two G451 gas peaks and spin axes on each native gravity field."""

from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_radial_flow import quadrature
from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_ring_forces import leaf_forces, ring_directions


RADII = np.array([1., 2., 4., 8., 12., 16.])
EPOCHS = ("earlier", "later")
SITES = ("tag", "full")


def split(a, b, c, d):
    """a,b,c,d vary axis first, then centre. Average the two substitution orders."""
    centre = .5*((c-a) + (d-b))
    axis = .5*((b-a) + (d-c))
    np.testing.assert_allclose(centre+axis, d-a, rtol=1.e-12, atol=1.e-26)
    return dict(centre=centre, axis=axis, interaction=(d-c)-(b-a),
                centre_at_old_axis=c-a, centre_at_new_axis=d-b,
                axis_at_old_centre=b-a, axis_at_new_centre=d-c)


def sample(handle, units, centre, axes):
    """One centre, two planes and two angular quadratures on each sphere."""
    centre = np.asarray(centre, dtype=float)
    if (centre.shape != (3,) or not np.all((0 <= centre) & (centre < 1))
            or len(axes) != 2 or units.box_kpc <= 2*max(RADII)):
        raise ValueError("Expected two axes and valid rings within a periodic volume")
    planes = [ring_directions(j, 256)[1] for j in axes]
    small, ws = quadrature(12)
    large, wl = quadrature(24)
    rays = np.vstack([*planes, small, large])
    offsets = RADII[:, None, None]*rays
    points = (centre + offsets.reshape(-1, 3)/units.box_kpc) % 1.
    h = handle["header"].attrs
    points = np.vstack([centre, np.minimum(points, np.nextafter(1., 0.))])
    levels, rows, g = leaf_forces(handle, points, h["levelmin"].item(), h["nlevelmax"].item())
    relative = (g[0]-g[1:]).reshape(offsets.shape) * (units.box_kpc*M_PER_KPC/units.time_seconds**2)
    inward = np.sum(relative*rays, axis=-1)
    hits = ((levels[1:] == levels[0]) & (rows[1:] == rows[0])).reshape(inward.shape)
    width = units.box_kpc / np.exp2(levels[1:].reshape(inward.shape))
    rings = []
    for i, radius in enumerate(RADII):
        a, b, s, t = np.split(inward[i], [256, 512, 512+len(ws)])
        entry = dict(radius_kpc=float(radius),
                     resolved=bool(radius >= 2*width[i].max() and not hits[i].any()),
                     max_leaf_kpc=float(width[i].max()), centre_hits=int(hits[i].sum()),
                     mean_288=float(s @ ws), mean_1152=float(t @ wl))
        for label, values in zip(EPOCHS, (a, b), strict=True):
            # Each decimated circle has 64 points and a different angular offset.
            entry[label] = dict(median_256=float(np.median(values)),
                                medians_64=np.median(values.reshape(64, 4), axis=0).tolist())
        rings.append(entry)
    return rings


def snapshot(path, model, state, frames, epoch):
    with h5py.File(path, "r") as handle:
        h = handle["header"].attrs
        a, box, h0 = (float(h[k].item()) for k in ("aexp", "boxlen_ini", "h0"))
        if (h["nstep_coarse"].item() != state["step"] or h["nboundary"].item() != 0
                or h["boxlen"].item() != 1 or np.asarray(h.get("qumond_force_enabled", 0)).item() != (model == "q")
                or state["active_stars"] or state["births"] or handle["sinks"].attrs["nsink"].item()):
            raise ValueError("Unexpected G451 gravity or population")
        if model == "q" and (h["qumond_source_generation"].item() != state["step"]
                             or handle["particles/mass"].size):
            raise ValueError("QUMOND requires contemporaneous forces and gas only")
        if model == "l" and not handle["particles/mass"].size:
            raise ValueError("The LCDM reference needs CDM")
        units = physical_units(path, a, box, h0)
        np.testing.assert_allclose([a, units.box_kpc], [state["aexp"], state["box_kpc"]],
                                   rtol=1.e-12, atol=0)
        result = {}
        for site in SITES:
            pair = {k: f["profiles"][f["selections"][site]] for k, f in frames.items()}
            axes = [pair[k]["j_kpc_kms"] for k in EPOCHS]
            output = {}
            for label in EPOCHS:
                output[label] = sample(handle, units, pair[label]["xyz_box"], axes)
            ref = {r["r_kpc"]: r["inward_m_s2"] for r in pair[epoch]["rings"]}
            for row in output[epoch][:4]:
                np.testing.assert_allclose(row[epoch]["medians_64"][0], ref[row["radius_kpc"]],
                                           rtol=1.e-10, atol=1.e-26)
            result[site] = output
    return result


def contrast(before, after, read):
    old = [read(before[c][j]) for c in EPOCHS for j in EPOCHS]
    new = [read(after[c][j]) for c in EPOCHS for j in EPOCHS]
    fixed = [y-x for x, y in zip(old, new, strict=True)]
    observed = new[-1]-old[0]
    np.testing.assert_allclose([fixed[0]+(new[-1]-new[0]), fixed[-1]+(old[-1]-old[0])],
                               observed, rtol=1.e-12, atol=1.e-26)
    return dict(fixed_earlier=fixed[0], fixed_later=fixed[-1], reselected=observed,
                at_earlier=split(*old), at_later=split(*new))


def compare(results):
    summary = {}
    for site in SITES:
        summary[site] = []
        for i, radius in enumerate(RADII):
            blocks = [{c: results[t][site][c][i] for c in EPOCHS} for t in EPOCHS]
            if any(row["radius_kpc"] != radius for pair in blocks for row in pair.values()):
                raise ValueError("Ring radii do not match")
            resolved = all(row["resolved"] for pair in blocks for row in pair.values())
            summary[site].append(dict(radius_kpc=float(radius), resolved=resolved,
                median_256=contrast(*blocks, lambda row: row["median_256"]),
                offsets_64=[contrast(*blocks, lambda row: row["medians_64"][j]) for j in range(4)]))
    return summary


def load(name):
    return json.loads(Path(name).read_text())


def both_epochs(model, old, new, left, right, frames):
    # Open a separate HDF5 file in each process. No open HDF5 handles are inherited.
    with ProcessPoolExecutor(max_workers=2, mp_context=multiprocessing.get_context("spawn")) as pool:
        tasks = {t: pool.submit(snapshot, Path(name), model, state, frames, t)
                 for t, name, state in zip(EPOCHS, (old, new), (left, right), strict=True)}
        return {t: future.result() for t, future in tasks.items()}


def main(model, old, new):
    history = load("earlier.json")
    first = load("earlier_report.json")
    history = history["centre_rings"][model]
    left = first["models"][model]
    if model == "q":
        data = load("later.json")["qumond"]
        right, latest = data["state"], data["frames"]
        if Path(new).resolve() != Path(data["snapshot"]):
            raise ValueError("Unexpected QUMOND checkpoint")
    else:
        right = load("later_report.json")["models"][model]
        latest = load("later.json")["centre_rings"][model]
    if first["stage"] != "step621" or model not in ("q", "l"):
        raise ValueError("Unexpected pair")
    np.testing.assert_allclose([left["aexp"], right["aexp"]], [.020007157295234, .025], rtol=1.e-12, atol=0)
    frames = dict(earlier=history, later=latest)
    results = both_epochs(model, old, new, left, right, frames)
    if model == "q":
        proof = load("evolution.json")["meshes"]["512"]
        for site in SITES:
            for label in EPOCHS:
                reference = (proof["unsplit_sites"]["old_"+site] if label == "earlier"
                             else proof["sites"][site]["rings"])
                for row, ref in zip(results["later"][site][label], reference, strict=True):
                    np.testing.assert_allclose(row[label]["medians_64"][0], ref["native_qumond_m_s2"],
                                               rtol=1.e-10, atol=1.e-26)
    print(json.dumps(dict(model=model, snapshots=[old, new], steps=[left["step"], right["step"]],
                          units="m/s^2, positive inward, changes are later minus earlier",
                          measurements=results, changes=compare(results)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
