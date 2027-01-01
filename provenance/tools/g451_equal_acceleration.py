"""Compare verified G451 curves at a shared baryonic acceleration."""
import argparse
from collections import defaultdict
from dataclasses import dataclass
from itertools import pairwise, product
import json
import math
from pathlib import Path

import numpy as np

from analyze_qumond_spherical_reference import A0_CGS, simple_nu_excess_factor
from rar_zoom_matched_rar import G_DAGGER, empirical_log_g, lcdm_source_steps, streaming_radii_by_model
from ramses_snapshot_units import M_PER_KPC


MODELS = ("l", "q")
MESHES = ("base", "fine", "wide")
FINE = MESHES.index("fine")
LOS_DIAGNOSTICS = ("los_fit_residual_rms_kms", "los_bulk_dispersion_rms_kms")


@dataclass
class RadialSegment:
    radii: np.ndarray
    log_gbar: np.ndarray
    native: np.ndarray
    log_fixed_source: np.ndarray
    projected: dict
    log_newtonian_baryons: np.ndarray | None = None
    log_newtonian_total: np.ndarray | None = None
    los_diagnostics: dict | None = None
    log_relative_gravity: np.ndarray | None = None

    def weights(self, log_gbar):
        start, end = self.log_gbar.T
        return (log_gbar - start) / (end - start)

    def bracket(self):
        return float(self.log_gbar.min(axis=1).max()), float(self.log_gbar.max(axis=1).min())


def interpolate(log_values, weight):
    """Interpolate two endpoints for each quantity without extrapolation."""
    if not np.all((-1e-12 <= weight) & (weight <= 1 + 1e-12)):
        raise ValueError("Baryonic acceleration lies outside a contributing radial segment")
    return log_values[:, :1] + np.diff(log_values, axis=1) * weight


def projected_tracks(views, index, radii, native_sign):
    tracks = defaultdict(dict)
    diagnostics = defaultdict(lambda: defaultdict(list))
    for view in views:
        first, last = view["rings"][index:index+2]
        if any(row["status"] != "ok" for row in (first, last)):
            continue
        speed = np.array([first["projected_kms"], last["projected_kms"]])
        if not np.all(np.isfinite(speed)):
            raise ValueError("Invalid fitted rotation speed")
        if np.all(speed * native_sign > 0):
            log_g = 2 * np.log10(abs(speed) * 1000.) - np.log10(radii * M_PER_KPC)
            inclination = view["inclination_deg"]
            tracks[inclination][view["azimuth_deg"]] = log_g
            for name in LOS_DIAGNOSTICS:
                if name in first and name in last:
                    values = np.array([first[name], last[name]], dtype=float)
                    if not np.isfinite(values).all() or (values < 0).any():
                        raise ValueError("Invalid projected velocity diagnostic")
                    diagnostics[inclination][name].append(values**2)
    return dict(tracks), diagnostics


def segments(rings, radii, usable, views, *, check_fit_radius=False):
    if not np.array_equal([row["radius_kpc"] for row in rings], radii):
        raise ValueError("The native and projected annuli have different radii")
    keys = [(view["inclination_deg"], view["azimuth_deg"]) for view in views]
    if len(set(keys)) != len(keys) or any(len(view["rings"]) != len(radii) for view in views):
        raise ValueError("Duplicated sightline or inconsistent projection annuli")
    # Legacy reports carry only a shared radius vector. A local fit also
    # records its own evaluation radius, which must match the force sample.
    for view in views:
        for row, radius in zip(view["rings"], radii, strict=True):
            if row["status"] != "ok":
                continue
            if (check_fit_radius or "radius_kpc" in row) and row.get("radius_kpc") != radius:
                raise ValueError("Projected velocity and baryonic force use different radii")

    for i, (inner, outer) in enumerate(pairwise(rings)):
        region = radii[i:i+2]
        if not set(region) <= usable:
            continue
        if inner.get("source_window") != outer.get("source_window"):
            continue
        if inner["flags"] or outer["flags"]:
            raise ValueError("A common ring has a native quality flag")
        native_speed = np.array([inner["vphi_kms"], outer["vphi_kms"]])
        if not np.isfinite(native_speed).all() or not np.all(native_speed * native_speed[0] > 0):
            continue
        gbar = np.array([[row["g_bar"][mesh] for row in (inner, outer)] for mesh in MESHES])
        native = np.array([[row[channel] for row in (inner, outer)] for channel in ("g_grav", "g_rot")])
        if not all(np.isfinite(values).all() and np.all(values > 0) for values in (gbar, native)):
            raise ValueError("An accepted annulus has invalid accelerations")
        log_gbar = np.log10(gbar)
        gradient = np.diff(log_gbar, axis=1)
        if not (np.all(gradient > 0) or np.all(gradient < 0)):
            continue
        def log_track(kind):
            name = f"fixed_source_{kind}_acceleration_m_s2"
            values = np.array([[(row.get(name) or {}).get(mesh) for row in (inner, outer)]
                               for mesh in MESHES], dtype=float)
            result = np.full_like(values, np.nan)
            np.log10(values, out=result, where=np.isfinite(values) & (values > 0))
            return result

        tracks, diagnostics = projected_tracks(views, i, region, np.sign(native_speed[0]))
        relative = np.array([[row.get("g_grav_relative_m_s2") for row in (inner, outer)]], dtype=float)
        log_relative = np.log10(relative) if np.isfinite(relative).all() and np.all(relative > 0) else None
        yield RadialSegment(region, log_gbar, np.log10(native), log_track("qumond"),
                            tracks, log_track("newtonian_baryon"), log_track("newtonian_total"),
                            los_diagnostics=diagnostics, log_relative_gravity=log_relative)


def difference_range(left, right):
    return [float(right.min() - left.max()), float(right.max() - left.min())]


def bounds(values):
    return [float(np.min(values)), float(np.max(values))]


def contrast_in_views(left, right):
    return dict(fine_median=float(np.median(right[:, FINE]) - np.median(left[:, FINE])),
                fine_view_range=difference_range(left[:, FINE], right[:, FINE]),
                view_and_source_mesh_range=difference_range(left, right))


def force_response(pair, weights):
    """Compare four forces at each mesh's own radius. Rows index Q meshes, columns LCDM."""
    fields = []
    for segment, weight in zip(pair, weights, strict=True):
        newton = segment.log_newtonian_baryons
        qumond = segment.log_fixed_source
        if newton is None or qumond is None:
            return {}
        # Sample the scalar control on the original rings before interpolation.
        # Otherwise even identical acceleration laws can give a spurious offset
        # when the models sample different chords of a curved relation.
        g = 10.**newton
        empirical = empirical_log_g(g)
        # The cutout solver applies nu to the vector field before the second
        # Poisson solve. This scalar comparison uses the radial median only.
        local = newton + np.log10(1. + simple_nu_excess_factor(g, A0_CGS / 100.))
        fields.append([np.diag(interpolate(values, weight))
                       for values in (newton, qumond, empirical, local)])
    (nl, ql, cl, sl), (nq, qq, cq, sq) = fields
    shift_n = nq[:, None] - nl
    shift_q = qq[:, None] - ql
    boost_l = np.broadcast_to(ql - nl, shift_n.shape)
    boost_q = np.broadcast_to((qq - nq)[:, None], shift_n.shape)
    interaction = boost_q - boost_l
    empirical_shift = (cq - nq)[:, None] - (cl - nl)
    local_shift = (sq - nq)[:, None] - (sl - nl)
    return dict(boost_on_l=boost_l, boost_on_q=boost_q, source_shift_newtonian=shift_n,
                source_shift_qumond=shift_q, boost_difference=interaction,
                empirical_difference=empirical_shift, excess_over_empirical=interaction - empirical_shift,
                simple_nu_difference=local_shift, excess_over_simple_nu=interaction - local_shift)


def response_summary(terms):
    if not terms:
        return dict(available_mesh_pairs=0, fine=None, source_mesh_ranges={})
    valid = np.isfinite(np.stack(list(terms.values()))).all(axis=0)
    fine = ({k: float(x[FINE, FINE]) for k, x in terms.items()} if valid[FINE, FINE] else None)
    spans = {k: bounds(x[valid]) for k, x in terms.items()} if valid.any() else {}
    return dict(available_mesh_pairs=int(valid.sum()), fine=fine, source_mesh_ranges=spans)


def fixed_source_response(pair, weights, gravity_l, gravity_q):
    """Split the native gravity contrast through the two fixed-source QUMOND solutions."""
    fixed_l, fixed_q = [np.diag(interpolate(row.log_fixed_source, weight))
                        for row, weight in zip(pair, weights, strict=True)]
    terms = {}
    for i, j in product(range(len(MESHES)), repeat=2):
        if np.isfinite(fixed_l[i]) and np.isfinite(fixed_q[j]):
            terms[i, j] = dict(
                fixed_lcdm_baryons=float(fixed_l[i] - gravity_l[i]),
                different_realized_baryons=float(fixed_q[j] - fixed_l[i]),
                native_qumond_minus_fixed_source=float(gravity_q[j] - fixed_q[j]),
            )
    limits = {key: bounds([t[key] for t in terms.values()])
              for key in next(iter(terms.values()), {})}
    result = dict(available_mesh_pairs=len(terms), fine=terms.get((FINE, FINE)), source_mesh_ranges=limits)
    result["law_by_source"] = response_summary(force_response(pair, weights))
    left = pair[0]
    if left.log_newtonian_total is not None and left.log_newtonian_baryons is not None:
        total, baryons = [np.diag(interpolate(field, weights[0]))
                          for field in (left.log_newtonian_total, left.log_newtonian_baryons)]
        values = np.column_stack((gravity_l, total, baryons, fixed_l))
        paths = {i: lcdm_source_steps(*row) for i, row in enumerate(values) if np.isfinite(row).all()}
        if paths:
            result["lcdm_cutout_path"] = dict(
                available_meshes=len(paths), fine=paths.get(FINE),
                source_mesh_ranges={key: bounds([row[key] for row in paths.values()])
                                    for key in next(iter(paths.values()))},
            )
    return result


def contrast(left, right, log_gbar):
    pair = (left, right)
    weights = [row.weights(log_gbar) for row in pair]
    native_l, native_q = [interpolate(row.native, weight) for row, weight in zip(pair, weights, strict=True)]
    gbar = float(10. ** log_gbar)
    empirical = float(empirical_log_g(gbar))
    labels = ("gravity", "rotation")
    has_relative = all(row.log_relative_gravity is not None for row in pair)
    if has_relative:
        relative_l, relative_q = [interpolate(row.log_relative_gravity, weight)
                                  for row, weight in zip(pair, weights, strict=True)]
        native_l, native_q = np.vstack((native_l, relative_l)), np.vstack((native_q, relative_q))
        labels += ("relative_gravity",)
    intrinsic = {
        name: dict(fine=float(q[FINE] - l[FINE]), source_mesh_range=difference_range(l, q))
        for name, l, q in zip(labels, native_l, native_q, strict=True)}
    model_residuals = {
        model: {k: dict(fine=float(row[FINE] - empirical), source_mesh_range=bounds(row - empirical))
                for k, row in zip(labels, estimates, strict=True)}
        for model, estimates in zip(MODELS, (native_l, native_q), strict=True)}
    g_l, v_l = native_l[:2]
    g_q, v_q = native_q[:2]
    streaming_l, streaming_q = v_l - g_l, v_q - g_q
    decomposition = dict(
        fixed_source_gravity=fixed_source_response(pair, weights, g_l, g_q),
        streaming_minus_gravity=dict(fine=float(streaming_q[FINE] - streaming_l[FINE]),
                                     source_mesh_range=difference_range(streaming_l, streaming_q)),
    )
    if has_relative:
        for name, l, q in (
            ("relative_gravity_minus_peculiar", native_l[2] - g_l, native_q[2] - g_q),
            ("streaming_minus_relative_gravity", v_l - native_l[2], v_q - native_q[2]),
        ):
            decomposition[name] = dict(fine=float(q[FINE] - l[FINE]), source_mesh_range=difference_range(l, q))
    projected = []
    for inc in sorted(left.projected.keys() & right.projected.keys()):
        l, q = [interpolate(np.asarray(list(row.projected[inc].values())), weight)
                for row, weight in zip(pair, weights, strict=True)]
        view = dict(
            inclination_deg=inc, usable_sightlines=dict(l=len(l), q=len(q)),
            fine_sightlines={
                m: [dict(azimuth_deg=pa, log10_g_m_s2=float(value))
                    for pa, value in zip(row.projected[inc], data[:, FINE], strict=True)]
                for m, row, data in zip(MODELS, pair, (l, q), strict=True)},
            residual_from_empirical_dex={
                m: dict(fine_median=float(np.median(data[:, FINE]) - empirical),
                        fine_view_range=bounds(data[:, FINE] - empirical),
                        view_and_source_mesh_range=bounds(data - empirical))
                for m, data in zip(MODELS, (l, q), strict=True)},
            projection_minus_streaming=contrast_in_views(l - v_l, q - v_q),
            **contrast_in_views(l, q),
        )
        los_by_model = {}
        for model, segment, weight in zip(MODELS, pair, weights, strict=True):
            quantities = (segment.los_diagnostics or {}).get(inc, {})
            if quantities:
                diagnostics = {}
                for key, variances in quantities.items():
                    values = np.sqrt(interpolate(np.asarray(variances), weight[FINE])[:, 0])
                    diagnostics[key] = dict(sightlines=len(values), median=float(np.median(values)), range=bounds(values))
                los_by_model[model] = diagnostics
        if los_by_model:
            view["los_velocity_diagnostics_fine_mesh"] = los_by_model
        projected.append(view)
    positions = [10. ** interpolate(np.log10(row.radii)[None, :], weight)[0, FINE]
                 for row, weight in zip(pair, weights, strict=True)]
    return dict(gbar_m_s2=gbar, empirical_g_m_s2=float(10. ** empirical),
                radii_proper_kpc=dict(zip(MODELS, map(float, positions))),
                intrinsic_residual_from_empirical_dex=model_residuals,
                q_minus_l_intrinsic_dex=intrinsic, q_minus_l_decomposition_dex=decomposition,
                q_minus_l_projected_dex=projected)


def resolution_contrast(coarse, fine):
    """Compare the model contrast inside all four native acceleration ranges."""
    if not math.isclose(coarse["aexp"], fine["aexp"], rel_tol=1e-11):
        raise ValueError("The paired profiles must use the same expansion factor")
    levels = ("l12", "l13")
    branches = {}
    report = dict(status="no_common_stellar_streaming", comparisons=[])
    for level, pair in zip(levels, (coarse, fine), strict=True):
        usable = streaming_radii_by_model(pair)
        if not all(usable.values()):
            return report
        radii = np.asarray(pair["proper_radii_kpc"], dtype=float)
        if (radii.ndim != 1 or len(radii) < 2 or not np.isfinite(radii).all() or radii[0] <= 0
                or not np.all(np.diff(radii) > 0) or any(not allowed <= set(radii) for allowed in usable.values())):
            raise ValueError("Invalid native annular support for the resolution comparison")
        for model in MODELS:
            branches[level, model] = list(segments(pair["models"][model]["rings"], radii, usable[model], []))

    report["eligible_segments"] = {
        level: {model: len(branches[level, model]) for model in MODELS} for level in levels
    }
    low_limit = float(np.log10(G_DAGGER))
    for rows in product(*branches.values()):
        brackets = [row.bracket() for row in rows]
        lower = max(interval[0] for interval in brackets)
        upper = min(interval[1] for interval in brackets)
        if lower >= upper:
            continue
        outward = all(np.all(np.diff(row.log_gbar) < 0) for row in rows)
        low_upper = min(upper, low_limit)
        samples = {lower, (lower + upper) / 2, upper}
        if outward and lower < low_upper:
            samples.update(((lower + low_upper) / 2, low_upper))
        measurements = []
        for log_gbar in sorted(samples):
            low = contrast(*rows[:2], log_gbar)
            high = contrast(*rows[2:], log_gbar)
            pair_contrasts = [value["q_minus_l_intrinsic_dex"] for value in (low, high)]
            change = {}
            for channel, high_value in pair_contrasts[1].items():
                if channel == "relative_gravity" and channel not in pair_contrasts[0]:
                    continue
                low_value = pair_contrasts[0][channel]
                change[channel] = dict(
                    fine=high_value["fine"] - low_value["fine"],
                    source_mesh_range=difference_range(np.asarray(low_value["source_mesh_range"]),
                                                        np.asarray(high_value["source_mesh_range"])),
                )
            measurements.append(dict(
                gbar_m_s2=low["gbar_m_s2"],
                radii_proper_kpc={level: value["radii_proper_kpc"]
                                  for level, value in zip(levels, (low, high), strict=True)},
                q_minus_l_intrinsic_dex=dict(zip(levels, pair_contrasts, strict=True)),
                l13_minus_l12_dex=change,
            ))
        report["comparisons"].append(dict(
            gbar_bounds_m_s2=[float(10.**lower), float(10.**upper)],
            below_empirical_scale_on_all_outward_branches_m_s2=(
                [float(10.**lower), min(float(10.**low_upper), G_DAGGER)]
                if outward and lower < low_upper else None),
            radial_segments_proper_kpc={
                level: {model: row.radii.tolist() for model, row in zip(MODELS, arm, strict=True)}
                for level, arm in zip(levels, (rows[:2], rows[2:]), strict=True)},
            samples=measurements,
        ))
    report.update(
        status="evaluated" if report["comparisons"] else "no_common_acceleration_interval",
        scope=("Each interpolation lies within the native range of all three baryonic meshes "
               "in both models and at both initial resolutions. Radii may differ among the four profiles."),
        ranges="Source mesh ranges give extrema over independent source reconstructions.",
    )
    return report


def compare(native, projected):
    """Accept None for intrinsic profiles when projection is unavailable."""
    stage = native["stage"]
    if projected is not None and projected["stage"] != stage:
        raise ValueError("Projection and native accelerations must use the same epoch")
    usable = streaming_radii_by_model(native)
    low = dict(reference_gbar_m_s2=G_DAGGER, native_intervals=[], intervals=[], common_projected_inclinations_deg=[])
    result = dict(stage=stage, status="no_common_stellar_streaming", comparisons=[],
                  common_projected_inclinations_deg=[], outward_low_acceleration=low)
    if not all(usable.values()):
        return result

    radii = np.asarray(native["proper_radii_kpc"], dtype=float)
    if (radii.ndim != 1 or len(radii) < 2 or not np.isfinite(radii).all() or radii[0] <= 0
            or not np.all(np.diff(radii) > 0) or any(not allowed <= set(radii) for allowed in usable.values())):
        raise ValueError("Invalid native annular support")
    if set(native["models"]) != set(MODELS) or (projected is not None and (
            projected["status"] != "evaluated" or not np.array_equal(projected["radii_kpc"], radii)
            or set(projected["models"]) != set(MODELS))):
        raise ValueError("Projection and native accelerations must use the same two radial profiles")
    branches = {}
    for m in MODELS:
        views = [] if projected is None else projected["models"][m]["views"]
        branches[m] = list(segments(native["models"][m]["rings"], radii, usable[m], views,
                                    check_fit_radius=projected is not None and "radial_method" in projected))
    result["eligible_segments"] = {m: len(rows) for m, rows in branches.items()}
    result["fine_overlapping_segment_pairs"] = 0
    for left, right in product(branches["l"], branches["q"]):
        if max(left.log_gbar[FINE].min(), right.log_gbar[FINE].min()) < min(
                left.log_gbar[FINE].max(), right.log_gbar[FINE].max()):
            result["fine_overlapping_segment_pairs"] += 1
        lower = max(left.bracket()[0], right.bracket()[0])
        upper = min(left.bracket()[1], right.bracket()[1])
        if lower >= upper:
            continue
        locations = dict(l=left.radii.tolist(), q=right.radii.tolist())
        samples = {lower, (lower + upper) / 2, upper}
        low_upper = min(upper, np.log10(G_DAGGER))
        inclinations = sorted(left.projected.keys() & right.projected.keys())
        if lower < low_upper and all(np.all(np.diff(row.log_gbar) < 0) for row in (left, right)):
            interval = dict(segments_proper_kpc=locations,
                            gbar_bounds_m_s2=[float(10. ** lower), min(float(10. ** low_upper), G_DAGGER)])
            low["native_intervals"].append(interval)
            if inclinations:
                low["intervals"].append(dict(interval, inclinations_deg=inclinations))
            samples.update(((lower + low_upper) / 2, low_upper))
        result["comparisons"].append(dict(
            segments_proper_kpc=locations, gbar_bounds_m_s2=[float(10. ** lower), float(10. ** upper)],
            samples=[contrast(left, right, value) for value in sorted(samples)],
        ))
    low["common_projected_inclinations_deg"] = sorted({i for row in low["intervals"] for i in row["inclinations_deg"]})
    result.update(
        common_projected_inclinations_deg=sorted({
            view["inclination_deg"]
            for match in result["comparisons"]
            for sample in match["samples"]
            for view in sample["q_minus_l_projected_dex"]
        }),
        status="evaluated" if result["comparisons"] else "no_common_acceleration_interval",
        method=("Logarithmic interpolation across adjacent accepted annuli in the same source window. "
                "Every sample lies within the "
                "baryonic acceleration range of all source reconstructions in both models. Each sightline "
                "must yield resolved rotation with the native sense at both endpoints."),
        decomposition_scope=("The gravity terms replace the native Lambda CDM field with fixed-source QUMOND "
                             "on its baryons, switch to the QUMOND realization's source, and restore its native "
                             "field. The Lambda CDM cutout path measures the Newtonian reconstruction, "
                             "removal of the CDM source and change from Newtonian to QUMOND gravity. "
                             "Each fixed-source solve is paired with its own baryonic acceleration mesh. "
                             "The law_by_source terms compare log10(QUMOND/Newtonian) on each source "
                             "without CDM. Both forces include sinks. The controls apply the empirical RAR "
                             "and the local simple nu function to those Newtonian values on the original rings before interpolation "
                             "at common gas-plus-stars acceleration. Differences are Q minus Lambda CDM. "
                             "The fixed-source substitutions use peculiar accelerations. The relative-gravity channel "
                             "includes the homogeneous acceleration of each cosmological background. "
                             "Streaming and projection terms give the successive offsets to the measured gas "
                             "rotation and fitted sky velocity. "
                             + native.get("fixed_source_scope", "")),
        ranges=("Ranges give extrema across the named reconstruction meshes and within-inclination sightlines. "
                "They describe sensitivity to these choices, separately from hydrodynamic resolution errors."),
    )
    return result


def angular_response(direct, raster, smoothed):
    """Separate changes in the apparent model contrast at fixed viewing angles."""
    if raster is None or direct is None:
        return dict(status="missing_reference_inclination")
    matched = {}
    shifts = {}
    for model in MODELS:
        profiles = [{row["azimuth_deg"]: row["log10_g_m_s2"] for row in view["fine_sightlines"][model]}
                    for view in (direct, raster, smoothed)]
        angles = sorted(set.intersection(*(set(profile) for profile in profiles)))
        matched[model] = angles
        if angles:
            shifts[model] = np.array([np.median([profile[a] for a in angles]) for profile in profiles])
    if len(shifts) != len(MODELS):
        return dict(status="no_shared_azimuth", matched_azimuths_deg=matched)
    initial, pixelized, final = shifts["q"] - shifts["l"]
    total = smoothed["fine_median"] - direct["fine_median"]
    return dict(status="evaluated", matched_azimuths_deg=matched,
                matched_reference_dex=float(initial), matched_smoothed_dex=float(final),
                pixelization_dex=float(pixelized - initial), gaussian_smoothing_dex=float(final - pixelized),
                sightline_selection_dex=float(total - (final - initial)), total_change_dex=float(total))


def index_sightlines(report):
    return {(tuple(pair["segments_proper_kpc"]["l"]), tuple(pair["segments_proper_kpc"]["q"]),
             sample["gbar_m_s2"], view["inclination_deg"]): view
            for pair in report["comparisons"] for sample in pair["samples"]
            for view in sample["q_minus_l_projected_dex"]}


def compare_beams(native, beams, direct=None):
    """Track the same position angles within each disc as the beam changes."""
    if beams["stage"] != native["stage"]:
        raise ValueError("Beam and native accelerations must use the same epoch")
    series = beams["series"]
    if not series:
        return dict(stage=beams["stage"], status=beams["status"], beams=[])
    widths = np.asarray([row["beam_fwhm_proper_kpc"] for row in series], dtype=float)
    if not np.all(np.isfinite(widths)) or widths[0] != 0 or not np.all(np.diff(widths) > 0):
        raise ValueError("The beam series must start with an unsmoothed raster and increase in width")
    metadata = {"radial_method": beams["radial_method"]} if "radial_method" in beams else {}
    results = [dict(beam_fwhm_proper_kpc=row["beam_fwhm_proper_kpc"], **compare(native, row | metadata))
               for row in series]
    raster = index_sightlines(results[0])
    reference = index_sightlines(compare(native, direct)) if direct is not None else raster
    for report in results:
        for key, view in index_sightlines(report).items():
            view["angular_response_fine_dex"] = angular_response(reference.get(key), raster.get(key), view)
    return dict(stage=beams["stage"], status="evaluated", sky_pixel_proper_kpc=beams["sky_pixel_proper_kpc"],
                reference="direct_projection" if direct is not None else "unsmoothed_raster",
                scope=("At each inclination and baryonic acceleration we match azimuths separately within "
                       "each model. We report changes in the QUMOND minus Lambda CDM contrast on the fine "
                       "source grid. The selection term accounts for changing sets of accepted sightlines."),
                beams=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("projected", type=Path)
    parser.add_argument("--beam-series", action="store_true")
    parser.add_argument("--unblurred", type=Path)
    args = parser.parse_args()
    if args.unblurred and not args.beam_series:
        parser.error("--unblurred requires --beam-series")
    native, projected = (json.loads(path.read_text()) for path in (args.native, args.projected))
    direct = json.loads(args.unblurred.read_text()) if args.unblurred else None
    result = compare_beams(native, projected, direct) if args.beam_series else compare(native, projected)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
