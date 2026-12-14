"""Test force reconstruction against native AMR and two aligned FFT cutouts."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from ngc2403_radial_contrast import STRIDES, contrast_weights
from rar_zoom_ring_forces import leaf_forces, radial_support
from rar_zoom_source import M_PER_KPC, extract, forces


def native(report):
    meta = report["source"]
    r = np.asarray(report["radii_kpc"])
    phi = np.asarray(report["azimuths_rad"])[:, None]
    x, z = np.asarray(report["major"]), np.asarray(report["disc_normal"])
    radial = np.cos(phi)*x + np.sin(phi)*np.cross(z, x)
    center = np.asarray(meta["center_box"])
    box = meta["physical_box_kpc"]
    pos = (center + r[:, None, None]*radial/box) % 1
    points = np.vstack([center, np.minimum(pos, np.nextafter(1., 0.)).reshape(-1, 3)])
    with h5py.File(meta["snapshot"], "r") as h:
        bounds = [int(np.asarray(h["header"].attrs[k]).item()) for k in ("levelmin", "nlevelmax")]
        levels, rows, acc = leaf_forces(h, points, *bounds)
    scale = box*M_PER_KPC/meta["time_seconds"]**2
    inward = -np.sum((acc[1:]-acc[0]).reshape(pos.shape)*radial, axis=2)*scale
    ids = np.column_stack([levels, rows])
    cells = ids[1:].reshape(len(r), len(phi), 2)
    return dict(inward_m_s2=inward.tolist(), median_m_s2=np.median(inward, axis=1).tolist(),
                center_hits=np.all(cells == ids[0], axis=2).sum(axis=1).tolist(),
                distinct_leaves=[len(np.unique(c, axis=0)) for c in cells],
                max_width_kpc=(box/2.**cells[:, :, 0].min(axis=1)).tolist(),
                support=radial_support(cells[None], r, [0.]))


def bends(radii, parent, cases):
    r = np.asarray(radii)
    support = {tuple(s["radii_kpc"]): s for s in parent["support"]}
    hits = np.asarray(parent["center_hits"])
    for stride in STRIDES:
        indices, weights = contrast_weights(np.log10(r), stride)
        for idx, w in zip(indices, weights):
            def contrast(field):
                g = np.asarray(field["median_m_s2"])[idx]
                return float(w @ np.log10(g)) if np.all(g > 0) else None

            stored = contrast(parent)
            values, signs = {}, []
            for key, case in cases.items():
                c = {k: contrast(v) for k, v in case["fields"].items()}
                q, h = c["qumond"], c["halo"]
                c["gap"] = None if None in (q, h) else q-h
                c["gap_native"] = None if None in (q, stored) else q-stored
                c["halo_minus_native"] = None if None in (h, stored) else h-stored
                signs.extend([c["gap"], c["gap_native"]])
                values[key] = c
            def shift(key):
                a, b = values[key]["gap"], values["base"]["gap"]
                return None if None in (a, b) else a-b
            triple = r[idx].tolist()
            disjoint = support[tuple(triple)]["disjoint_rings"] and not hits[idx].any()
            same = None if None in signs else bool(min(signs)>0 or max(signs)<0)
            margin = None if None in signs else min(map(abs, signs))
            yield dict(min_abs_gap_dex=margin, radii_kpc=triple, stride=stride, native_dex=stored, contrasts_dex=values,
                       larger_box_shift_dex=shift("wide"), finer_pitch_shift_dex=shift("fine"),
                       disjoint_native_rings_and_center=bool(disjoint), same_nonzero_gap_sign=same)


def compare(snapshot, center, level, mesh, radii, normal, major):
    if mesh*2 > 2**level or level >= 22 or len(radii) < 3:
        raise ValueError("Need three rings and space for a double-width and a finer cutout")
    before = snapshot.stat()
    cases = {}
    for key, lev, n in (("base", level, mesh), ("wide", level, 2*mesh), ("fine", level+1, 2*mesh)):
        # Release both source cubes before constructing the next pair.
        report = forces(*extract(snapshot, center, lev, n, anchor_level=level), radii, normal, major)
        if report["source"]["mass_msun"]["cdm"] <= 0:
            raise ValueError("No CDM in the reconstructed halo cutout")
        if key == "base":
            parent = native(report)
        diff = np.asarray(report["fields"]["halo"]["inward_m_s2"])-parent["inward_m_s2"]
        report["halo_minus_native_m_s2"] = dict(rms=np.sqrt(np.mean(diff**2, axis=1)).tolist(),
                                               peak_abs=np.max(abs(diff), axis=1).tolist())
        cases[key] = report
    after = snapshot.stat()
    if (before.st_ino, before.st_size, before.st_mtime_ns) != (after.st_ino, after.st_size, after.st_mtime_ns):
        raise ValueError("Snapshot changed during extraction")
    base, fine = (cases[k]["source"] for k in ("base", "fine"))
    np.testing.assert_array_equal(np.asarray(base["start"])*2, fine["start"])
    for family, mass in base["mass_msun"].items():
        np.testing.assert_allclose(fine["mass_msun"][family], mass, rtol=1.e-11, atol=0)
    return dict(cases=cases, native=parent, bends=list(bends(radii, parent, cases)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("snapshot", type=Path)
    cli.add_argument("output", type=Path)
    for name in ("center", "normal", "major"):
        cli.add_argument("--"+name, type=float, nargs=3, required=True)
    cli.add_argument("--level", type=int, required=True)
    cli.add_argument("--mesh", type=int, required=True)
    cli.add_argument("--radii-kpc", type=float, nargs="+", required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = compare(args.snapshot, args.center, args.level, args.mesh, args.radii_kpc, args.normal, args.major)
    payload = json.dumps(data, allow_nan=False, indent=2)
    with args.output.open("x") as stream:
        stream.write(payload)
