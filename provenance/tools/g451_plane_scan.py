"""Measure the signed peculiar acceleration on common rings in the two G451 zooms."""
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
from pathlib import Path

import h5py
import numpy as np

from g451_radial_flow import quadrature
from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_ring_forces import leaf_forces, ring_directions

MODELS = ("l", "q")
RADII = np.array([8., 12., 16.])
ORDERS = (12, 24)


def normals(order):
    """An unoriented plane has two opposite normals. Integrate over one hemisphere."""
    if order < 4 or order % 2:
        raise ValueError("Expected even quadrature order >= 4")
    axes, w = quadrature(order)
    keep = axes[:, 2] > 0
    return axes[keep], 2*w[keep]


def radial(g0, field, rays):
    """Project the difference with the central acceleration along the inward ray."""
    if not np.isfinite(field).all() or not np.isfinite(g0).all():
        raise ValueError("Invalid gravity")
    inward = np.sum((g0 - field)*rays, axis=-1)
    return np.stack([np.median(v, axis=-1) for v in
                     (inward, inward[..., ::2], inward[..., 1::2])], axis=-1)


def classify(values, usable, w):
    """Full solid-angle fractions. Axis 0 indexes cases, axis 1 planes, axis 2 azimuth rules."""
    if values.shape != (2, len(w), 3) or usable.shape != values.shape[:2]:
        raise ValueError("Inconsistent plane arrays")
    if not np.isfinite(values).all() or not (w > 0).all():
        raise ValueError("Invalid samples or weights")
    np.testing.assert_allclose(w.sum(), 1., atol=1e-14, rtol=0)
    ok = usable.all(axis=0)
    a, b = np.sign(values[:, :, 0])
    stable = (np.sign(values[:, :, :1]) == np.sign(values[:, :, 1:])).all(axis=(0, 2))
    masks = {"in_in": (a > 0) & (b > 0), "out_out": (a < 0) & (b < 0),
             "in_out": (a > 0) & (b < 0), "out_in": (a < 0) & (b > 0),
             "zero": (a == 0) | (b == 0)}
    def fractions(cut):
        return {key: float(w[cut & mask].sum()) for key, mask in masks.items()}
    result = dict(all_resolved=fractions(ok), same_sign_at_both_offsets=fractions(ok & stable),
                  unresolved=float(w[~ok].sum()), offset_sensitive=float(w[ok & ~stable].sum()))
    np.testing.assert_allclose(sum(result["all_resolved"].values()) + result["unresolved"], 1.)
    np.testing.assert_allclose(sum(result["same_sign_at_both_offsets"].values()) +
                               result["unresolved"] + result["offset_sensitive"], 1.)
    return result


def sample(handle, units, centre, rays):
    centre = np.asarray(centre)
    if centre.shape != (3,) or not ((centre >= 0) & (centre < 1)).all() or units.box_kpc <= 2*max(RADII):
        raise ValueError("Unexpected peak or box")
    delta = RADII[:, None, None, None]*rays
    points = (centre + delta.reshape(-1, 3)/units.box_kpc) % 1.
    h = handle["header"].attrs
    levels, rows, g = leaf_forces(handle, np.vstack([centre, np.minimum(points, np.nextafter(1., 0.))]),
                                  h["levelmin"].item(), h["nlevelmax"].item())
    values = radial(g[0], g[1:].reshape(delta.shape), rays)*(units.box_kpc*M_PER_KPC/units.time_seconds**2)
    hits = ((levels[1:] == levels[0]) & (rows[1:] == rows[0])).reshape(delta.shape[:-1])
    width = units.box_kpc / np.exp2(levels[1:].reshape(delta.shape[:-1]).min(axis=-1))
    resolved = (RADII[:, None] >= 2*width) & ~hits.any(axis=-1)
    return values, resolved, width


def read_field(path, model, state, centres, axes):
    path = Path(path)
    rays = np.array([ring_directions(axis, 128)[1] for axis in axes])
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
        return [sample(handle, units, centre, rays) for centre in centres]


def combine(values, usable, weights):
    """At each radius, cross both centres and both fields at fixed plane normal."""
    result = {}
    for k, name in enumerate(MODELS):
        result["fields_at_peak_"+name] = classify(values[:, k], usable[:, k], weights)
        result["peaks_in_field_"+name] = classify(values[k], usable[k], weights)
    return result


def epoch(stage, pool):
    folder = Path(stage)
    name, *paths = (folder/"snapshots.txt").read_text().split()
    if name != stage or len(paths) != 2:
        raise ValueError("Wrong snapshot pair")
    state = json.loads((folder/"report.json").read_text())["models"]
    for key in ("aexp", "box_kpc"):
        np.testing.assert_allclose(state["l"][key], state["q"][key], rtol=1.e-12, atol=0.)
    profiles = json.loads((folder/"measurements.json").read_text())["centre_rings"]
    frames = [profiles[m]["profiles"][profiles[m]["selections"]["tag"]] for m in MODELS]
    centres = np.array([f["xyz_box"] for f in frames])
    spins = np.array([ring_directions(f["j_kpc_kms"], 128)[0] for f in frames])
    rules = [normals(n) for n in ORDERS]
    # Pass the original two spin vectors to the basis constructor to match the 64-ray reference.
    axes = np.vstack([[f["j_kpc_kms"] for f in frames], *[r[0] for r in rules]])
    jobs = [pool.submit(read_field, path, m, state[m], centres, axes) for path, m in zip(paths, MODELS)]
    raw = [job.result() for job in jobs]
    values, usable, widths = [np.array([[item[k] for item in field] for field in raw]) for k in range(3)]
    ref = json.loads((folder/"reference.json").read_text())
    if ref["azimuths"] != 64 or ref["step"] != state["q"]["step"]:
        raise ValueError("Wrong native reference")
    for i, m in enumerate(MODELS):
        np.testing.assert_array_equal(centres[i], ref["peak_positions_box"][m])
        by_radius = {r["radius_proper_kpc"]: r for r in ref["meshes"]["512"]["frames"][m]}
        np.testing.assert_allclose(values[i, i, :, i, 1], [by_radius[r]["native_m_s2"] for r in RADII],
                                   rtol=1.e-10, atol=1.e-26)
        np.testing.assert_array_equal(usable[i, i, :, i], [by_radius[r]["native_amr_resolved"] for r in RADII])
    np.savez_compressed(folder/"samples.npz", acceleration_m_s2=values, resolved=usable,
                        widest_leaf_kpc=widths, centres=centres, radii_kpc=RADII,
                        normals=np.vstack([spins, axes[2:]]), weights=np.r_[0., 0., rules[0][1], rules[1][1]])
    rows = []
    for i, radius in enumerate(RADII):
        v, ok = values[:, :, i], usable[:, :, i]
        row = dict(radius_proper_kpc=radius, spin_medians_m_s2=v[:, :, :2].tolist(),
                   spin_resolved=ok[:, :, :2].tolist(), max_leaf_kpc=widths[:, :, i].max(axis=-1).tolist())
        start = 2
        for n, (_, w) in zip(ORDERS, rules):
            cut = slice(start, start+len(w))
            row[str(n)] = combine(v[:, :, cut], ok[:, :, cut], w)
            start += len(w)
        rows.append(row)
    return dict(redshift=ref["redshift"], separation_proper_kpc=ref["peak_separation_proper_kpc"],
                spin_angle_deg=float(np.degrees(np.arccos(np.clip(abs(spins[0] @ spins[1]), 0., 1.)))),
                rings=rows)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2, mp_context=multiprocessing.get_context("spawn")) as pool:
        print(json.dumps({key: epoch(key, pool) for key in ("step621", "z39")}, indent=2, allow_nan=False))
