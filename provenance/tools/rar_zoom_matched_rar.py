"""Compare QUMOND and halo forces against a shared Newtonian baryon map."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from rar_zoom_force_convergence import measure_change, model_gap, ring_index
from ngc2403_radial_contrast import STRIDES, contrast_weights

G_DAGGER = 1.2e-10
MODELS = ("qumond", "halo")
SCALES = ("coarse", "fine")


def lcdm_source_steps(log_native, log_total, log_baryons, log_qumond):
    """Break up the change from native Lambda CDM to QUMOND on the same baryons."""
    return dict(native_to_cutout_newtonian=float(log_total-log_native),
                remove_cdm=float(log_baryons-log_total),
                switch_baryons_to_qumond=float(log_qumond-log_baryons))


def streaming_radii_by_model(report):
    """Use the native quality masks, including older reports with a common mask."""
    ranges = report.get("native_streaming_radii_kpc")
    if ranges is None:
        shared = {row["radius_kpc"] for row in report["common_streaming_rings"]}
        return {model: shared.copy() for model in "lq"}
    if set(ranges) != {"l", "q"}:
        raise ValueError("Expected native annulus support for both G451 models")
    return {model: set(ranges[model]) for model in "lq"}


def empirical_log_g(g):
    """Descriptive empirical RAR, in log10(m/s^2)."""
    return np.log10(g) - np.log10(-np.expm1(-np.sqrt(g / G_DAGGER)))


def envelope(values):
    lo, hi = min(values.values()), max(values.values())
    return dict(dex=values, minimum_dex=lo, maximum_dex=hi,
                same_nonzero_sign=bool(lo > 1.e-13 or hi < -1.e-13))


def ringwise_range(left, right, weights):
    """Exact extrema if each radius and field can choose either mesh."""
    terms = weights[:, None, None] * (left[:, :, None] - right[:, None, :])
    lo = float(terms.min(axis=(1, 2)).sum())
    hi = float(terms.max(axis=(1, 2)).sum())
    return dict(minimum_dex=lo, maximum_dex=hi, same_nonzero_sign=lo > 1.e-13 or hi < -1.e-13)


def residuals(forces, weights):
    # Each matrix is (radius, resolution). Keep a single mesh across
    # each radial window, but vary the baryon and total meshes independently.
    reference = empirical_log_g(forces["baryon"])
    result = {}
    for model in MODELS:
        total = np.log10(forces[model])
        result[model] = envelope({
            f"{s}_bar_{b}": float(weights @ (total[:, i] - reference[:, j]))
            for i, s in enumerate(SCALES) for j, b in enumerate(SCALES)})
        result[model]["ringwise"] = ringwise_range(total, reference, weights)
    # Shared reference cancels exactly. Varying it separately for the two
    # models would invent an extra error in their difference.
    q, h = (np.log10(forces[m]) for m in MODELS)
    result["qumond_minus_halo"] = envelope({
        f"{s}_{t}": float(weights @ (q[:, i] - h[:, j]))
        for i, s in enumerate(SCALES) for j, t in enumerate(SCALES)})
    result["qumond_minus_halo"]["ringwise"] = ringwise_range(q, h, weights)
    return result


def sampling_flags(row):
    """Keep missing leaf information distinct from measured radial overlap."""
    issues = []
    if row["status"] != "measured":
        issues.append("nonpositive_inward_force")
    if not row["all_max_widths_decreased"]:
        issues.append("width_not_reduced")
    if row["touches_center_leaf"]:
        issues.append("center_overlap")
    for model, levels in row["radial_support"].items():
        for level, data in levels.items():
            disjoint = data.get("disjoint_rings") if data else None
            if disjoint is not True:
                reason = "radial_overlap" if disjoint is False else "unknown_support"
                issues.append(f"{model}_{level}_{reason}")
    return issues


def compare(baryon, qumond, halo):
    pairs = dict(baryon=baryon, qumond=qumond, halo=halo)
    if len({r["snapshot"] for pair in pairs.values() for r in pair}) != 6:
        raise ValueError("Six distinct snapshots required")
    changes = {name: measure_change(*pair) for name, pair in pairs.items()}
    maps = {name: ring_index(change) for name, change in changes.items()}
    for name in MODELS:
        if maps[name].keys() != maps["baryon"].keys():
            raise ValueError("Different physical ring locations")
        for ref, model in zip(baryon, pairs[name], strict=True):
            for key in ("scale_factor", "azimuths_per_ring", "center_box", "disc_normal",
                        "physical_box_kpc", "time_unit_seconds"):
                if not np.allclose(ref[key], model[key], rtol=1e-12, atol=1e-14):
                    raise ValueError(f"Unmatched {key} for {name}")
    # Circular acceleration and the empirical reference refer to the midplane.
    keys = sorted(k for k in maps["baryon"] if k[0] == 0.)
    if not keys:
        raise ValueError("No midplane samples")
    radii = np.array([k[1] for k in keys])
    field = "inward_force_median_m_s2_coarser_finer"
    forces = {name: np.array([index[k][field] for k in keys]) for name, index in maps.items()}
    if any(not np.isfinite(f).all() for f in forces.values()):
        raise ValueError("Nonfinite acceleration")

    def window(idx, w):
        rows = [index[keys[i]] for index in maps.values() for i in idx]
        samples = {m: f[idx] for m, f in forces.items()}
        bad = [m for m, f in samples.items() if np.any(f <= 0)]
        flags = dict(all_max_widths_decreased=all(
            r["maximum_leaf_width_ratio_finer_to_coarser"] < 1 for r in rows),
            touches_center_leaf=any(any(r["azimuths_in_center_leaf_coarser_finer"]) for r in rows))
        if bad:
            return dict(flags, status="nonpositive_inward_force", unsupported_models=bad)
        return dict(flags, status="measured", residuals=residuals(samples, w))

    rings = [dict(window([i], np.ones(1)), radius_kpc=float(r),
                  inward_m_s2={m: f[i].tolist() for m, f in forces.items()})
             for i, r in enumerate(radii)]
    contrasts = []
    for stride in STRIDES:
        indices, weights = contrast_weights(np.log10(radii), stride)
        for idx, w in zip(indices, weights, strict=True):
            contrasts.append(dict(window(idx, w), stride=stride, radii_kpc=radii[idx].tolist()))
    direct = [row for row in model_gap(changes["qumond"], changes["halo"]) if row["height_kpc"] == 0.]
    support = {name: {tuple(r["radii_kpc"]): r["radial_support"] for r in change["curvature"]
                      if r["height_kpc"] == 0.} for name, change in changes.items()}
    for row, check in zip(contrasts, direct, strict=True):
        row["radial_support"] = {m: data[tuple(row["radii_kpc"])] for m, data in support.items()}
        row["sampling_issues"] = sampling_flags(row)
        if row["status"] == "measured":
            for key, value in row["residuals"]["qumond_minus_halo"]["dex"].items():
                np.testing.assert_allclose(value, check["primary_minus_control"][key+"_dex"],
                                           rtol=0., atol=1.e-13)
    return dict(g_dagger_m_s2=G_DAGGER, force_order=list(SCALES),
                scale_factor=baryon[0]["scale_factor"], rings=rings, contrasts=contrasts,
                excluded_off_plane_locations=len(maps["baryon"])-len(keys),
                source_assumption="Identical prescribed baryons across six solves, to be verified separately")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for role in ("baryon", *MODELS):
        cli.add_argument("--"+role, type=Path, nargs=2, metavar=("COARSE", "FINE"), required=True)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    reports, manifest = {}, {}
    for role in ("baryon", *MODELS):
        reports[role] = []
        for scale, path in zip(SCALES, getattr(args, role), strict=True):
            blob = path.read_bytes()
            report = json.loads(blob)
            reports[role].append(report)
            manifest[role+"_"+scale] = dict(path=str(path.resolve()), snapshot=report["snapshot"],
                                             sha256=hashlib.sha256(blob).hexdigest())
    result = dict(compare(**reports), inputs=manifest)
    text = json.dumps(result, indent=2, allow_nan=False)
    with args.output.open("x") as stream:
        stream.write(text+"\n")


if __name__ == "__main__":
    main()
