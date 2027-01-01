"""Signed radial momentum contributions to the matched G451 streaming offset."""

import math

import numpy as np

from g451_equal_acceleration import FINE, MODELS, difference_range, interpolate
from ramses_snapshot_units import M_PER_KPC


def ring_terms(row, relative):
    """Resolve a single native ring in the same acceleration frame as the RAR."""
    budget = row["radial_momentum"]
    if budget["radial_velocity_frame"] != "peculiar":
        raise ValueError("Unknown radial momentum frame")
    scale = row["radius_kpc"] * M_PER_KPC / 1.e6
    rotation = budget["streaming_v2_km2_s2"]
    weighted = budget["density_weighted_gravity_v2_km2_s2"]
    variance = budget["azimuthal_variance_km2_s2"]
    median = scale * row["g_grav"]
    gravity = scale * row["g_grav_relative_m_s2"] if relative else median
    if (not all(map(math.isfinite, (rotation, weighted, variance, median, gravity)))
            or min(rotation, median, gravity) <= 0 or variance < 0
            or not math.isclose(rotation, scale * row["g_rot"], rel_tol=1.e-11)
            or not math.isclose(rotation, row["vphi_kms"]**2, rel_tol=1.e-11)):
        raise ValueError("Inconsistent native force or streaming speed in the momentum budget")
    # Scale signed squared-speed differences by the reciprocal logarithmic
    # mean. This identity is well defined even for identical speeds.
    gap = gravity - rotation
    if gap == 0:
        factor = -1. / (rotation * math.log(10.))
    elif abs(gap) < .5 * rotation:
        factor = -math.log1p(gap / rotation) / (gap * math.log(10.))
    else:
        factor = (math.log10(rotation) - math.log10(gravity)) / gap

    pieces = dict(azimuthal_variance=variance, median_minus_density_weighted=median-weighted)
    if relative:
        pieces["background"] = gravity-median
    stencil = budget["radial_stencil"]
    radial = bool(stencil and stencil["disjoint_rings"] and not stencil["overlaps_centre_cell"])
    if radial:
        if len(stencil["radii_kpc"]) != 3 or stencil["radii_kpc"][1] != row["radius_kpc"]:
            raise ValueError("Radial derivative belongs to a different ring")
        pieces.update(thermal_pressure=budget["thermal_support_km2_s2"],
                      radial_flux=budget["radial_momentum_flux_km2_s2"])
        terms = [rotation, variance, pieces["thermal_pressure"], pieces["radial_flux"],
                 budget["gravity_minus_midplane_terms_km2_s2"]]
        if not all(map(math.isfinite, terms)) or not math.isclose(
                math.fsum(terms), weighted, abs_tol=1.e-11*max(map(abs, terms)), rel_tol=1.e-11):
            raise ValueError("Native radial momentum terms do not close")
    vertical = {}
    for sample in budget.get("vertical_samples", []):
        height = sample["half_height_proper_kpc"]
        flux = sample["vertical_flux_term_km2_s2"]
        if (flux is None or sample["overlaps_centre_cell"] or sample["azimuths"] <= 0
                or sample["azimuths_with_three_distinct_leaves"] != sample["azimuths"]):
            continue
        if not math.isfinite(flux) or not math.isfinite(height) or height <= 0 or height in vertical:
            raise ValueError("Invalid vertical momentum sample")
        vertical[height] = flux
    return dict(factor=factor, gap=gap, pieces=pieces, vertical=vertical)


def momentum_contrast(profiles, pairs, log_points, relative):
    """Compare only derivatives measured at all eight contributing native rings."""
    source = {}
    for level, pair in pairs.items():
        for model, segment in pair.items():
            rings = profiles[level]["models"][model]["rings"]
            lookup = {ring["radius_kpc"]: ring for ring in rings}
            rows = [lookup[r] for r in segment.radii]
            if any("radial_momentum" not in row for row in rows):
                return dict(status="missing_native_momentum")
            source[level, model] = [ring_terms(row, relative) for row in rows]
    all_rings = [item for endpoints in source.values() for item in endpoints]
    common = sorted(set.intersection(*(set(item["pieces"]) for item in all_rings)))
    heights = sorted(set.intersection(*(set(item["vertical"]) for item in all_rings)))
    coverage = {level: {m: [dict(radius_kpc=float(r), radial="thermal_pressure" in item["pieces"],
                                  vertical_kpc=sorted(item["vertical"]))
                            for r, item in zip(pair[m].radii, source[level, m], strict=True)]
                        for m in MODELS} for level, pair in pairs.items()}

    def coefficients(item, height):
        terms = {key: item["pieces"][key] for key in common}
        if height is not None:
            terms["vertical_flux"] = item["vertical"][height]
        terms["remainder"] = item["gap"] - math.fsum(terms.values())
        return {key: item["factor"] * value for key, value in terms.items()}

    def tracks(level, model, height):
        segment = pairs[level][model]
        left, right = [coefficients(item, height) for item in source[level, model]]
        weights = np.asarray([segment.weights(x) for x in log_points])
        terms = {key: left[key] + weights * (right[key] - left[key]) for key in left}
        field = segment.log_relative_gravity[0] if relative else segment.native[0]
        offset = (segment.native[1] - field)[None, :]
        expected = np.vstack([interpolate(offset, weight) for weight in weights])
        np.testing.assert_allclose(sum(terms.values()), expected, atol=2.e-12, rtol=1.e-11)
        return terms

    cases = []
    for height in heights or [None]:
        levels = {}
        for level in pairs:
            left, right = [tracks(level, m, height) for m in MODELS]
            levels[level] = {
                key: dict(l_fine=left[key][:, FINE].tolist(), q_fine=right[key][:, FINE].tolist(),
                          q_minus_l_fine=(right[key][:, FINE] - left[key][:, FINE]).tolist(),
                          q_minus_l_mesh_range=[difference_range(l, q)
                                                for l, q in zip(left[key], right[key], strict=True)])
                for key in left}
        cases.append(dict(half_height_proper_kpc=height, terms_dex=levels))
    return dict(status="evaluated", gbar_m_s2=(10.**np.asarray(log_points)).tolist(),
                common_radial_derivative="thermal_pressure" in common, common_heights_kpc=heights,
                native_support=coverage, comparisons=cases,
                scope="Signed contributions to log10(g_rot/g_grav) at matched g_bar. "
                      "Fluxes use peculiar velocities. The remainder includes time dependence, "
                      "sampling error and all terms without common spatial support.")
