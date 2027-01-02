"""Compare five periodic gravity solutions at the same G451 centres and orientations."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import set_workers

from g451_parent_cdm import project_mesh
from g451_plane_scan import MODELS, ORDERS, RADII, normals
from rar_zoom_ring_forces import ring_directions

FIELDS = ("newtonian_gas_and_cdm", "newtonian_lcdm_gas", "qumond_lcdm_gas",
          "newtonian_qumond_gas", "qumond_qumond_gas")
# Ordered as before and after. Positive means inward after central subtraction.
PAIRS = {"models": (0, 4), "remove_cdm": (0, 1), "law_l": (1, 2), "law_q": (3, 4),
         "gas_newton": (1, 3), "gas_qumond": (2, 4)}
MESHES = (256, 512)


def geometry(centres, axes, box):
    rays = np.asarray([ring_directions(axis, 128)[1] for axis in axes])
    rays = np.broadcast_to(rays, (len(RADII), *rays.shape))
    offset = (RADII[:, None, None, None] * rays).reshape(-1, 3) / box
    return {m: (np.vstack((c, (c + offset) % 1.)), rays) for m, c in zip(MODELS, centres)}


def medians(projected):
    lcdm, qumond, total = projected
    fields = [total, lcdm["newtonian"], lcdm["qumond"], qumond["newtonian"], qumond["qumond"]]
    array = np.stack(fields)
    if not np.isfinite(array).all() or array.shape[-1] != 128:
        raise ValueError("Invalid radial accelerations")
    return np.stack([np.median(a, axis=-1) for a in
                     (array, array[..., ::2], array[..., 1::2])], axis=-1)


def fractions(values, weights):
    """Two meshes x five solutions x planes x (128, even 64, odd 64)."""
    if (values.shape != (2, 5, len(weights), 3) or not np.isfinite(values).all()
            or not np.isfinite(weights).all() or not (weights > 0).all()):
        raise ValueError("Missing fields or invalid angular weights")
    np.testing.assert_allclose(weights.sum(), 1., atol=1.e-14, rtol=0.)
    result = {}
    for case, (left, right) in PAIRS.items():
        pair = np.sign(values[:, [left, right]])
        a, b = pair[-1, :, :, 0]
        fixed = (pair == pair[-1:, :, :, :1]).all(axis=(0, 1, 3))
        masks = dict(in_out=(a > 0) & (b < 0), out_in=(a < 0) & (b > 0),
                     in_in=(a > 0) & (b > 0), out_out=(a < 0) & (b < 0), zero=(a*b == 0))
        row = {name: float(weights @ mask) for name, mask in masks.items()}
        np.testing.assert_allclose(sum(row.values()), 1., atol=1.e-14, rtol=0.)
        opposite = pair[:, 0, :, 0] * pair[:, 1, :, 0] < 0
        row.update(coarse_opposite=float(weights @ opposite[0]),
                   fine_opposite=float(weights @ opposite[1]),
                   stable_opposite=float(weights @ (opposite[1] & fixed)),
                   unstable=float(weights @ ~fixed),
                   mesh_disagreement=float(weights @ (pair[0, :, :, 0] != pair[1, :, :, 0]).any(axis=0)))
        result[case] = row
    return result


def inputs(folder):
    def read(name):
        return json.loads((folder / name).read_text())
    stage, l, q = (folder / "snapshots.txt").read_text().split()
    ref, source, report = map(read, ("reference.json", "mass.json", "report.json"))
    state = report["models"]
    assert stage == folder.name == report["stage"] and report["scope"] == "pair"
    assert source["snapshot"] == q and source["step"] == state["q"]["step"] == ref["step"]
    assert ref["azimuths"] == 64 and all(not state[m][key] for m in MODELS
                                        for key in ("births", "active_stars", "sinks"))
    box = ref["parent_box_proper_kpc"]
    for m in MODELS:
        np.testing.assert_allclose([state[m]["box_kpc"], 1/state[m]["aexp"]-1],
                                   [box, ref["redshift"]], rtol=1.e-12, atol=0.)
    mass = (source if stage == "step621" else source["meshes"]["256"])["parent_gas_mass_msun"]
    frames = read("measurements.json")["centre_rings"]
    spins = [frames[m]["profiles"][frames[m]["selections"]["tag"]]["j_kpc_kms"] for m in MODELS]
    centres = np.array([state[m]["peaks"]["tag"]["xyz_box"] for m in MODELS])
    np.testing.assert_array_equal(centres, [ref["peak_positions_box"][m] for m in MODELS])
    rules = [normals(n) for n in ORDERS]
    axes = np.vstack([spins, *[a for a, w in rules]])
    weights = np.concatenate([[0., 0.], *[w for a, w in rules]])
    with np.load(folder/"native.npz", allow_pickle=False) as native:
        np.testing.assert_array_equal(native["centres"], centres)
        np.testing.assert_array_equal(native["radii_kpc"], RADII)
        np.testing.assert_allclose(native["weights"], weights, atol=1.e-15, rtol=0.)
        np.testing.assert_allclose(native["normals"], axes/np.linalg.norm(axes, axis=1)[:, None], atol=1.e-14)
        assert native["resolved"].all()
    return dict(l=Path(l), q=Path(q)), state, ref, mass, geometry(centres, axes, box), weights


def verify_reference(values, reference):
    """Require the original gas spin and 64 azimuths to recover all five prior medians."""
    for k, m in enumerate(MODELS):
        rows = {r["radius_proper_kpc"]: r for r in reference["frames"][m]}
        for i, r in enumerate(RADII):
            assert rows[r]["parent_resolved"] and rows[r]["native_amr_resolved"]
            expected = [rows[r]["inward_median_m_s2"][name] for name in FIELDS]
            np.testing.assert_allclose(values[k, :, i, k, 1], expected, rtol=1.e-9, atol=1.e-25)


def main(folder):
    paths, state, ref, mass, points, weights = inputs(folder)
    meshes, checks = [], {}
    for n in MESHES:
        if RADII.min() < 2*ref["parent_box_proper_kpc"]/n:
            raise ValueError("Ring not resolved on both uniform meshes")
        fields, meta = project_mesh(paths, state, points, n.bit_length()-1, 8, mass)
        residuals = meta["poisson_residuals"]
        if not all(0 <= v < 1.e-8 for v in (residuals["lcdm_newtonian_total"],
                   *residuals["lcdm_gas"].values(), *residuals["qumond_gas"].values())):
            raise ValueError("Unconverged Poisson field")
        values = np.stack([medians([solution[m] for solution in fields]) for m in MODELS])
        del fields
        previous = ref["meshes"][str(n)]
        verify_reference(values, previous)
        for kind, v in meta["lcdm_masses_msun"].items():
            np.testing.assert_allclose(v, previous["lcdm_masses_msun"][kind], rtol=1.e-10, atol=0.)
        checks[str(n)] = meta
        meshes.append(values)
    # Mesh, centre, field, radius, normal, azimuth rule.
    array = np.stack(meshes)
    rows = []
    for k, m in enumerate(MODELS):
        for i, radius in enumerate(RADII):
            start = 2
            for order in ORDERS:
                end = start + order**2
                row = fractions(array[:, k, :, i, start:end], weights[start:end])
                rows.append(dict(centre=m, radius_kpc=float(radius), planes=order**2, comparisons=row))
                start = end
            assert start == len(weights) == array.shape[-2]
    np.savez_compressed(folder/"medians.npz", m_s2=array, weights=weights,
                        radii=RADII, meshes=MESHES, fields=FIELDS)
    result = dict(stage=folder.name, redshift=ref["redshift"], mesh_checks=checks, rows=rows)
    (folder/"fractions.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    assert __debug__ and sys.argv[1] in ("step621", "z39")
    with set_workers(2):
        main(Path(sys.argv[1]))
