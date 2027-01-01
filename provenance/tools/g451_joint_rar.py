"""Compare G451 at fixed baryonic acceleration in four resolved, projected discs."""

from collections import defaultdict
from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

from g451_equal_acceleration import FINE, MODELS, difference_range, interpolate, projected_tracks, segments
from g451_l13_history import EPOCHS, projection_decision
from g451_l13_resume_guard import dependent_axes
from g451_pressure import momentum_contrast
from g451_force_ordering import ordering, source_dependence, velocity_precision, velocity_tracks
from g451_sky_rotation import BEAM_FWHM_KPC, paired_views
from g451_rotation_shape import compare as rotation_shape
from g451_selection import selection_limits
from g451_gas_weights import weight_ordering
from rar_zoom_matched_rar import G_DAGGER, empirical_log_g, streaming_radii_by_model
from zoom_stellar_groups import measure as stellar_catalogue

LEVELS = ("l12", "l13")


SENSE_SCOPE = (
    "At fixed inclination the primary comparison requires both fitted speeds to agree in "
    "sign with the intrinsic azimuthal flow. The sensitivity test includes opposite signs "
    "at both radii because squaring the speed removes that distinction. It excludes zeros, "
    "sign changes and failed fits. Each range spans the two resolutions, independent source "
    "meshes and independent position angles. Opposite signs alone cannot establish "
    "counterrotation. The test does not change disc selection or the primary comparison.")


def segment_index(profile, sky):
    if (sky["status"] != "evaluated" or profile["stage"] != sky["stage"]
            or list(sky["radii_kpc"]) != list(profile["proper_radii_kpc"])):
        raise ValueError("The projection must use the same native epoch and radii")
    radii = np.asarray(profile["proper_radii_kpc"], dtype=float)
    usable = streaming_radii_by_model(profile)
    return {m: {tuple(s.radii): s for s in segments(
        profile["models"][m]["rings"], radii, usable[m], sky["models"][m]["views"],
        check_fit_radius=True)} for m in MODELS}


def projected_acceleration(pair, inc, log_gbar, selected=None):
    # Each simulation defines its own spin and azimuthal origin. Vary the
    # position angles independently and include all three source grids.
    tracks = {}
    for m in MODELS:
        row = pair[m]
        angles = row.projected[inc]
        keys = sorted(angles) if selected is None else selected[m]
        values = np.asarray([angles[pa] for pa in keys])
        tracks[m] = interpolate(values, row.weights(log_gbar))
    return tracks


def contrast(tracks):
    l, q = (tracks[m] for m in MODELS)
    return dict(fine_median=float(np.median(q[:, FINE]) - np.median(l[:, FINE])),
                view_and_mesh_range=difference_range(l, q))


def profile_statistics(tracks, log_reference):
    """Difference the two endpoints at fixed position angle and source mesh."""
    return residual_statistics(np.stack(tracks, axis=-1) - log_reference)


def residual_statistics(residual):
    change = residual[:, :, 0] - residual[:, :, -1]
    return dict(fine_median_dex=np.median(residual[:, FINE, :], axis=0).tolist(),
                view_and_mesh_range_dex=[residual.min(axis=(0, 1)).tolist(), residual.max(axis=(0, 1)).tolist()],
                outer_minus_inner_fine_median_dex=float(np.median(change[:, FINE])),
                outer_minus_inner_range_dex=[float(change.min()), float(change.max())])


def dynamical_residuals(pair, projected, log_points, log_reference, *, relative_gravity):
    """Decompose the projected RAR along the same view and source-grid tracks."""
    components = {}
    for model in MODELS:
        segment = pair[model]
        field = (np.vstack((segment.log_relative_gravity, segment.native[1:]))
                 if relative_gravity else segment.native)
        gravity, streaming = np.stack([interpolate(field, segment.weights(x)) for x in log_points], axis=-1)
        observed = np.stack([sample[model] for sample in projected], axis=-1)
        terms = dict(gravity_minus_empirical=(gravity - log_reference)[None, :],
                     streaming_minus_gravity=(streaming - gravity)[None, :],
                     projection_minus_streaming=observed - streaming)
        np.testing.assert_allclose(sum(terms.values()), observed - log_reference, rtol=0., atol=1.e-12)
        for name, piece in terms.items():
            components.setdefault(name, {})[model] = residual_statistics(piece)

    for models in components.values():
        left, right = (models[m] for m in MODELS)
        left_range, right_range = (np.asarray(models[m]["view_and_mesh_range_dex"]) for m in MODELS)
        models["q_minus_l"] = dict(
            fine_median_dex=np.subtract(right["fine_median_dex"], left["fine_median_dex"]).tolist(),
            view_and_mesh_range_dex=[(right_range[0] - left_range[1]).tolist(),
                                     (right_range[1] - left_range[0]).tolist()],
            outer_minus_inner_fine_median_dex=(right["outer_minus_inner_fine_median_dex"]
                                               - left["outer_minus_inner_fine_median_dex"]),
            outer_minus_inner_range_dex=[
                right["outer_minus_inner_range_dex"][0] - left["outer_minus_inner_range_dex"][1],
                right["outer_minus_inner_range_dex"][1] - left["outer_minus_inner_range_dex"][0]],
        )
    return components


def direction(bounds):
    if bounds[0] > 0:
        return "q_above_l"
    if bounds[1] < 0:
        return "q_below_l"
    return "includes_zero"


def sense_test(pair, profiles, projections, log_bounds, views):
    """Test the effect of using native rotation sense to select direct sky fits."""
    # segment_index already checked fit radii, sightline uniqueness and the
    # common native sign at both radii. Keep the two endpoints coupled.
    def empty_counts():
        return {k: {m: dict(aligned=[], opposite=[], sign_change=[], zero=[], unresolved=[])
                    for m in MODELS} for k in LEVELS}

    expanded = {k: {} for k in LEVELS}
    census = defaultdict(empty_counts)
    for k in LEVELS:
        radii = list(profiles[k]["proper_radii_kpc"])
        for m in MODELS:
            segment = pair[k][m]
            i = radii.index(segment.radii[0])
            native = profiles[k]["models"][m]["rings"][i]["vphi_kms"]
            sky = projections[k]["models"][m]["views"]
            opposite, _ = projected_tracks(sky, i, segment.radii, -np.sign(native))
            tracks = {inc: dict(angles) for inc, angles in segment.projected.items()}
            for inc, angles in opposite.items():
                tracks.setdefault(inc, {}).update(angles)
            expanded[k][m] = replace(segment, projected=tracks)
            for view in sky:
                inc, pa = view["inclination_deg"], view["azimuth_deg"]
                rows = view["rings"][i:i+2]
                if pa in segment.projected.get(inc, {}):
                    category = "aligned"
                elif pa in opposite.get(inc, {}):
                    category = "opposite"
                elif any(row["status"] != "ok" for row in rows):
                    category = "unresolved"
                elif any(row["projected_kms"] == 0 for row in rows):
                    category = "zero"
                else:
                    category = "sign_change"
                census[inc][k][m][category].append(pa)

    primary = {v["inclination_deg"]: v for v in views}
    results = []
    for inc, angles in sorted(census.items()):
        direct = primary.get(inc)
        row = dict(inclination_deg=inc, azimuths_deg=angles,
                   aligned_direction=direct["direction"] if direct else None,
                   aligned_range_dex=direct["joint_range_dex"] if direct else None,
                   either_sense_direction=None, either_sense_range_dex=None)
        if all(inc in expanded[k][m].projected for k in LEVELS for m in MODELS):
            # Each log-acceleration contrast is affine on this interval.
            limits = [contrast(projected_acceleration(expanded[k], inc, x))["view_and_mesh_range"]
                      for k in LEVELS for x in log_bounds]
            bounds = [min(a for a, b in limits), max(b for a, b in limits)]
            row.update(either_sense_direction=direction(bounds), either_sense_range_dex=bounds)
        results.append(row)
    return results


def beam_indices(profiles, beams):
    """Rebuild the same native segments for each raster at the two resolutions."""
    pixels = []
    result = {w: {} for w in BEAM_FWHM_KPC}
    for k in LEVELS:
        data = beams[k]
        widths = tuple(s["beam_fwhm_proper_kpc"] for s in data["series"])
        if (data["status"] != "evaluated" or data["stage"] != profiles[k]["stage"]
                or widths != BEAM_FWHM_KPC):
            raise ValueError("Different G451 beam series")
        pixels.append(data["sky_pixel_proper_kpc"])
        for w, sky in zip(widths, data["series"], strict=True):
            result[w][k] = segment_index(profiles[k], sky)
    if not all(math.isfinite(x) and x > 0 for x in pixels) or pixels[0] != pixels[1]:
        raise ValueError("Different G451 sky pixel sizes")
    return result


def beam_ordering(pair, indices, inclinations, log_bounds, clean):
    """Hold each orientation fixed across direct, pixelized and smoothed comparisons."""
    if not clean:
        return dict(status="coarse_cdm_inside_outer_radius")
    if not inclinations:
        return dict(status="no_shared_projected_inclination")
    series = {"direct": pair}
    for width, index in indices.items():
        series[f"raster_{width:g}_kpc"] = {
            k: {m: index[k][m][tuple(pair[k][m].radii)] for m in MODELS} for k in LEVELS}

    selected = {}
    missing = []
    for inc in inclinations:
        keep = {k: {} for k in LEVELS}
        for k in LEVELS:
            for m in MODELS:
                angles = [set(s[k][m].projected.get(inc, {})) for s in series.values()]
                shared = set.intersection(*angles)
                keep[k][m] = sorted(shared)
                if angles[0] != shared:
                    missing.append(dict(level=k, model=m, inclination_deg=inc,
                                        lost_azimuths_deg=sorted(angles[0] - shared)))
        if all(keep[k][m] for k in LEVELS for m in MODELS):
            selected[inc] = keep
    evidence = dict(azimuths_deg=selected, lost_direct_views=missing,
                    full_direct_coverage=not missing)
    if not selected:
        return dict(status="no_common_beam_sightlines", **evidence)

    estimates = {}
    speed_tracks = []
    for name, current in series.items():
        samples = {}
        for inc, keep in selected.items():
            samples[inc] = {
                k: [projected_acceleration(current[k], inc, x, keep[k]) for x in log_bounds]
                for k in LEVELS}
            speed_tracks.extend(velocity_tracks(pair[k], samples[inc][k], log_bounds) for k in LEVELS)
        report = ordering(pair, samples, log_bounds, clean)
        if report["status"] == "evaluated":
            estimates[name] = report["open_intervals_gbar_m_s2"]

    # Projected speeds remain defined even if the optional counterfactual
    # force in a periodic cutout is nonpositive on one source mesh.
    evidence["matched_velocity_precision"] = velocity_precision(speed_tracks, log_bounds)
    if len(estimates) != len(series):
        return dict(status="incomplete_fixed_source_forces", **evidence)

    # Each returned constraint is an open interval. Intersect the bounds
    # in acceleration space without choosing a grid of evaluation points.
    overlap = {}
    for sign, terms in estimates["direct"].items():
        overlap[sign] = {}
        for term in terms:
            ranges = [s[sign][term] for s in estimates.values()]
            span = None
            if all(ranges):
                lo = max(x[0] for x in ranges)
                hi = min(x[1] for x in ranges)
                if math.log10(hi) - math.log10(lo) > 16*np.finfo(float).eps*max(abs(math.log10(lo)), 1.):
                    span = [lo, hi]
            overlap[sign][term] = span
    return dict(status="evaluated", **evidence, by_projection_m_s2=estimates,
                matched_open_intervals_gbar_m_s2=overlap,
                full_support_open_intervals_gbar_m_s2=overlap if not missing else None)


def joint_intervals(resolution, projections, particles, *, beams=None):
    """Require the same outward interval and inclination in both cosmologies at both levels."""
    matches = resolution["stellar_centre_matches"]
    if any(matches[m]["status"] != "matched" for m in MODELS):
        return dict(status="unverified_stellar_match", intervals=[])
    common = resolution["equal_acceleration"]["comparisons"]
    candidates = [row for row in common if row["below_empirical_scale_on_all_outward_branches_m_s2"]]
    if not candidates:
        return dict(status="no_four_way_low_acceleration_interval", intervals=[])
    index = {level: segment_index(resolution["profiles"][level], projections[level]) for level in LEVELS}
    beam_index = beam_indices(resolution["profiles"], beams) if beams is not None else None
    census = {level: {m: {r["radius_kpc"]: r for r in particles[level][m]["apertures"]}
                      for m in MODELS} for level in LEVELS}
    records = []
    for row in candidates:
        radii = row["radial_segments_proper_kpc"]
        pair = {k: {m: index[k][m][tuple(radii[k][m])] for m in MODELS} for k in LEVELS}
        tracks = [pair[k][m] for k in LEVELS for m in MODELS]
        if not all(np.all(np.diff(s.log_gbar, axis=1) < 0) for s in tracks):
            raise ValueError("A selected low-acceleration branch does not decline outwards")
        relative_gravity = all(s.log_relative_gravity is not None for s in tracks)
        lo, hi = row["below_empirical_scale_on_all_outward_branches_m_s2"]
        expected = [10.**max(s.bracket()[0] for s in tracks),
                    min(G_DAGGER, 10.**min(s.bracket()[1] for s in tracks))]
        if not (0 < lo < hi <= G_DAGGER and np.allclose([lo, hi], expected, rtol=1.e-12, atol=0)):
            raise ValueError("The selected interval differs from the four source-grid brackets")
        # Cumulative counts at each outer endpoint bound the whole interval.
        outer = {k: {m: census[k][m][radii[k][m][-1]] for m in MODELS} for k in LEVELS}
        clean = all(outer[k]["l"]["coarse_cdm_count"] == 0 for k in LEVELS)
        inclinations = sorted(set.intersection(*(set(s.projected) for s in tracks)))
        views = []
        endpoints = {}
        log_points = np.linspace(math.log10(lo), math.log10(hi), 3)
        log_reference = empirical_log_g(10.**log_points)
        for inc in inclinations:
            samples = []
            values = {k: [projected_acceleration(pair[k], inc, x) for x in log_points] for k in LEVELS}
            endpoints[inc] = {k: (values[k][0], values[k][-1]) for k in LEVELS}
            profiles = {k: {m: profile_statistics([s[m] for s in values[k]], log_reference)
                            for m in MODELS} for k in LEVELS}
            dynamics = {k: dynamical_residuals(pair[k], values[k], log_points, log_reference,
                                               relative_gravity=relative_gravity) for k in LEVELS}
            for i, log_gbar in enumerate(log_points):
                estimates = {k: contrast(values[k][i]) for k in LEVELS}
                low, high = (estimates[k] for k in LEVELS)
                delta = high["fine_median"] - low["fine_median"]
                samples.append(dict(gbar_m_s2=float(10.**log_gbar), q_minus_l_dex=estimates,
                                    l13_minus_l12_fine_dex=delta,
                                    l13_minus_l12_range_dex=difference_range(
                                        np.asarray(low["view_and_mesh_range"]),
                                        np.asarray(high["view_and_mesh_range"]))))
            # Every individual Q-L track is affine in log(g_bar). Its extrema
            # on this segment lie at the two endpoints, even when medians cross.
            limits = [s["q_minus_l_dex"][k]["view_and_mesh_range"] for s in samples for k in LEVELS]
            bounds = [min(x[0] for x in limits), max(x[1] for x in limits)]
            views.append(dict(inclination_deg=inc, samples=samples,
                              projected_residuals=profiles,
                              dynamical_residuals=dynamics,
                              azimuths_deg={k: {m: sorted(pair[k][m].projected[inc]) for m in MODELS}
                                            for k in LEVELS},
                              joint_range_dex=bounds, direction=direction(bounds)))
        records.append(dict(gbar_bounds_m_s2=[lo, hi], radial_segments_proper_kpc=radii,
                            gravity_frame="proper_relative" if relative_gravity else "peculiar",
                            rotation_sense_test=sense_test(pair, resolution["profiles"], projections,
                                                           log_points[[0, -1]], views),
                            radial_momentum=(momentum_contrast(resolution["profiles"], pair, log_points,
                                                               relative_gravity) if views else None),
                            native_gas_weights=weight_ordering(resolution["profiles"], pair, log_points[[0,-1]]),
                            source_dependence=source_dependence(pair, log_points[[0,-1]], clean),
                            force_ordering=ordering(pair, endpoints, log_points[[0,-1]], clean),
                            outer_apertures=outer, no_coarse_cdm_enclosed=clean, views=views))
        if beam_index is not None:
            records[-1]["beam_ordering"] = beam_ordering(
                pair, beam_index, inclinations, log_points[[0, -1]], clean)
    supported = [r for r in records if r["views"]]
    clear = [r for r in supported if r["no_coarse_cdm_enclosed"]]
    status = ("matched_support" if clear else
              "coarse_cdm_inside_outer_radius" if supported else "no_shared_projected_inclination")
    return dict(status=status, intervals=records, projected_intervals=len(supported),
                projected_intervals_without_enclosed_coarse_cdm=len(clear))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_native(path, manifests, base):
    run = path.parents[1]
    if (path.resolve(strict=True) != path or run.parent != base / "runs" or (run / "FAILED").exists()
            or not (run / "COMPLETE").is_file()):
        raise ValueError("Unverified native G451 output")
    for name in ("artifacts.sha256", "checkpoint.sha256"):
        if digest(run / name) != manifests[name]:
            raise ValueError("G451 writer manifest changed after the resolution comparison")
    listed = {line.split(maxsplit=1)[1].removeprefix("./")
              for line in (run / "checkpoint.sha256").read_text().splitlines()}
    if str(path.relative_to(run)) not in listed:
        raise ValueError("Missing native snapshot digest")
    subprocess.run(["sha256sum", "--strict", "--status", "-c", "checkpoint.sha256"], cwd=run, check=True)
    return path.stat()


def stellar_spin(path, group, aexp):
    motion = group["kinematics"]
    if "leave_one_out_spin" not in motion:
        # The pinned G451 profiles use a one-proper-kpc link and at least two stars.
        catalogue = stellar_catalogue(path, 1., 2, kinematics=True)
        current = next((row for row in catalogue["groups"]
                        if row["first_star_id"] == group["first_star_id"]), None)
        if (current is None or not math.isclose(catalogue["scale_factor"], aexp, rel_tol=1.e-11)
                or any(current[k] != value for k, value in group.items() if k != "kinematics")
                or any(current["kinematics"][k] != value for k, value in motion.items())):
            raise ValueError("The spin measurement uses a different stellar association or frame")
        motion = current["kinematics"]
    # Earlier writers could report a direction for one survivor by roundoff.
    omitted = motion["leave_one_out_spin"]
    if group["stars"] == 2:
        omitted = dict(defined_axes=0, undefined_axes=2, maximum_axis_change_deg=None)
    return dict(first_star_id=group["first_star_id"], stars=group["stars"],
                stellar_mass_msun=group["stellar_mass_msun"], spin_axis=motion["spin_axis"],
                effective_stellar_count=motion["effective_stellar_count"],
                leave_one_out_spin=omitted)


def compare_stellar_spin(paths, profiles):
    frames = {level: {model: stellar_spin(paths[level][model], profiles[level]["models"][model]["group"],
                                         profiles[level]["aexp"])
                      for model in MODELS} for level in LEVELS}
    differences = {}
    for model in MODELS:
        coarse, fine = (np.asarray(frames[level][model]["spin_axis"]) for level in LEVELS)
        differences[model] = float(np.degrees(np.arctan2(np.linalg.norm(np.cross(coarse, fine)), coarse @ fine)))
    return dict(frames=frames, l12_l13_oriented_axis_angle_deg=differences,
                single_star_dependent_frames=dependent_axes(frames),
                scope="The first projected interval remains available. If removing one star erases "
                      "the spin axis in any frame, the search continues at the next available epoch. "
                      "Finite angle changes measure sensitivity without imposing a tilt threshold. "
                      "The angle between resolutions also includes changes in the stellar distribution.")


def run(base, record):
    from g451_radial_purity import particle_profile

    if record["status"] != "ready":
        raise ValueError("The first low-acceleration comparison is not ready")
    phase = record["epoch"]
    analysis = base / "analysis"
    pair = analysis / f"g451_l13_{phase}_pair_{record['pair_job']}"
    high = analysis / f"g451_l13_{phase}_projected_{record['projected_job']}"
    comparison = analysis / f"g451_ic_resolution_compare-{phase}_{record['comparison_job']}"

    def read(directory, name):
        return json.loads((directory / name).read_text())

    data = read(comparison, "comparison.json")
    resolution = data["stellar_rar_resolution"]
    native = resolution["profiles"]
    high_native = read(pair, "stellar_rar.json")
    target = read(pair, "rotation_review.json")["lcdm_resolution"]
    if (not target["meets_target"] or target["target"] != 1_000_000
            or target["count_bounds"][0] < target["target"]):
        raise ValueError("The L13 stellar centre lacks the required particle count")
    if projection_decision(read(high, "equal_acceleration.json"), phase) != "outward_low_acceleration":
        raise ValueError("No measured L13 low-acceleration interval")
    for k in LEVELS:
        if (native[k]["stage"] != f"{k}-{phase}" or
                not math.isclose(native[k]["aexp"], EPOCHS[phase], rel_tol=1.e-11)):
            raise ValueError("Inconsistent epoch stamps")
    paths = {k: {m: Path(record["snapshots"][k][m]) for m in MODELS} for k in LEVELS}
    for m in MODELS:
        direct = high_native["models"][m]
        repeat = native["l13"]["models"][m]
        for key in ("snapshot", "selected", "stellar_centres", "group", "particle_aperture"):
            if direct[key] != repeat[key]:
                raise ValueError(f"Different L13 stellar association or snapshot in {m}")
        if high_native["proper_radii_kpc"] != native["l13"]["proper_radii_kpc"]:
            raise ValueError("Different L13 force radii")
        for a, b in zip(direct["rings"], repeat["rings"], strict=True):
            if any(a[key] != b[key] for key in ("flags", "source_window", "radius_kpc")):
                raise ValueError("Different L13 native radial support")
            if a.get("gas_tracer") != b.get("gas_tracer"):
                raise ValueError("Different L13 gas tracer moments")
            for key in ("g_grav", "g_grav_relative_m_s2", "g_rot", "vphi_kms"):
                first, second = a.get(key), b.get(key)
                if first != second and (first is None or second is None
                                        or not math.isclose(first, second, rel_tol=1.e-10)):
                    raise ValueError(f"Different L13 native force or streaming sample: {key}")
            for key in ("base", "fine", "wide"):
                if not math.isclose(a["g_bar"][key], b["g_bar"][key], rel_tol=1.e-10):
                    raise ValueError("Different L13 baryonic acceleration")
    matched = all(resolution["stellar_centre_matches"][m]["status"] == "matched" for m in MODELS)
    supported = any(row["below_empirical_scale_on_all_outward_branches_m_s2"]
                    for row in resolution["equal_acceleration"]["comparisons"])
    particles = {}
    projections = {"l13": read(high, "projected_rotation.json")}
    beams = {"l13": read(high, "beam_rotation.json")}
    stats = {}
    for k in ("l13", "l12"):
        if k == "l12" and not (matched and supported):
            continue
        particles[k] = {}
        for m, path in paths[k].items():
            if str(path) != native[k]["models"][m]["snapshot"]:
                raise ValueError("Stellar measurement uses a different snapshot")
            manifests = data["models"][m]["manifest_digests"][LEVELS.index(k)]
            stats[path] = verify_native(path, manifests, base)
            particles[k][m] = particle_profile(path, m, int(k[1:]), native[k])
    if "l12" in particles:
        projections["l12"] = paired_views(paths["l12"], native["l12"], beam_widths=BEAM_FWHM_KPC)
        beams["l12"] = projections["l12"]["beam_rotation"]
    result = joint_intervals(resolution, projections, particles, beams=beams)
    result["stellar_selection"] = selection_limits(native, data["models"])
    result["rotation_shape"] = {
        k: dict(direct=rotation_shape(native[k], projections[k]),
                matched_beams=rotation_shape(native[k], projections[k], beams[k])) for k in projections}
    result["source_dependence_scope"] = (
        "At fixed Newtonian acceleration from gas and stars, compare log10(QUMOND/Newtonian) "
        "on the QUMOND and Lambda CDM baryon distributions, in that order. Both periodic cutout "
        "solves include sinks and exclude CDM and imposed external fields. The controls apply "
        "the empirical RAR and the local simple nu function separately to the sink-inclusive "
        "Newtonian radial median before interpolation. Each excess subtracts the corresponding "
        "control difference from the boost difference. It can reflect geometry, radial "
        "sampling, centring and boundaries. Open intervals require the same sign across both "
        "resolutions and all independent mesh pairs. These intrinsic forces require no sightline.")
    result["native_gas_weights_scope"] = (
        "Open intervals in baryonic acceleration compare native squared mean speeds divided by "
        "radius on both resolutions. Each source mesh can vary independently. The weights range "
        "from total gas density to tracer density independently at each endpoint. This changes "
        "the sampled mean of one cell velocity field at fixed stellar frame, forces and radial "
        "selection. The tracer follows the initial mask and can be diluted by stellar ejecta. "
        "A missing or reversed signal precludes the signed comparison. These intervals do not "
        "establish tracer rotational support, ancestry, sky coverage or absence of coarse CDM.")
    result["velocity_precision_scope"] = (
        "The fractional error applies independently to each fitted speed at its native radius, "
        "holding radii, baryonic accelerations, sightline selection and geometry fixed. The limit "
        "is the first possible tie across matched projections. Full coverage requires "
        "full_direct_coverage. A common multiplicative speed factor per disc cancels from the "
        "outer-minus-inner change. The 10 per cent stress test has no confidence interpretation.")
    result["rotation_sense_test_scope"] = SENSE_SCOPE
    result["beam_scope"] = (
        "At fixed baryonic acceleration, intersect the sign intervals from the direct fit, the "
        "pixel grid and the 0.5 and 1 kpc Gaussian beams. Each accepted azimuth must resolve "
        "both annuli at every width. Full support requires every directly accepted orientation "
        "at each shared inclination. The same-radius slopes use a separate radial selection.")
    if result.get("projected_intervals"):
        result["stellar_spin"] = compare_stellar_spin(paths, native)
    for path, before in stats.items():
        after = path.stat()
        if (before.st_ino, before.st_mtime_ns, before.st_size) != (after.st_ino, after.st_mtime_ns, after.st_size):
            raise ValueError("A native checkpoint changed during the comparison")
    result.update(epoch=phase, aexp=data["aexp"], lcdm_resolution=target,
                  stellar_centre_matches=resolution["stellar_centre_matches"], particle_profiles=particles,
                  scope=("Direct cool-gas projections at common inclinations. The ranges vary position angles "
                         "and the three source grids independently. Counts exclude coarse CDM only inside "
                         "each listed sphere. Exterior tides, common ancestry and convergence require separate checks."))
    return result, projections.get("l12")


def replay_sense(base, job):
    """Reconstruct the sensitivity test for an older joint job from small products."""
    from g451_first_rar_observer import job_id, read_small, receipt

    analysis = base / "analysis"
    directory = analysis / f"g451_joint_measure_{job_id(job)}"
    evidence = {}
    _, product = receipt(directory, evidence, "G451_JOINT_RAR_VERIFIED measure ready")
    observed = product("observed.json")
    if observed != product("verified.json"):
        raise ValueError("Different observations before and after the measurement")
    record = json.loads(observed)
    original = json.loads(product("joint.json"))
    phase = record["epoch"]
    if (record["status"] != "ready" or phase not in EPOCHS or original["epoch"] != phase
            or not math.isclose(original["aexp"], EPOCHS[phase], rel_tol=1.e-11)):
        raise ValueError("Different G451 measurement epoch")

    def parent(path):
        # Restrict reads to the two named files, checked against the hashes
        # that the pinned observer recorded before the native measurement.
        return json.loads(read_small(path, evidence, {path.name: record["evidence"].get(str(path))}))

    high = analysis / f"g451_l13_{phase}_projected_{job_id(record['projected_job'])}"
    comparison = analysis / f"g451_ic_resolution_compare-{phase}_{job_id(record['comparison_job'])}"
    resolution = parent(comparison / "comparison.json")["stellar_rar_resolution"]
    sky = dict(l12=json.loads(product("projected-l12.json")), l13=parent(high / "projected_rotation.json"))
    replay = joint_intervals(resolution, sky, original["particle_profiles"])
    if replay["status"] != original["status"]:
        raise ValueError("Different four-way support in the archived comparison")
    intervals = []
    for old, new in zip(original["intervals"], replay["intervals"], strict=True):
        keys = ("gbar_bounds_m_s2", "radial_segments_proper_kpc", "no_coarse_cdm_enclosed", "views")
        if any(old[key] != new[key] for key in keys):
            raise ValueError("Cannot reproduce the archived primary sightlines")
        intervals.append({key: new[key] for key in (*keys[:-1], "rotation_sense_test")})
    return dict(job=job, epoch=phase, status=replay["status"], intervals=intervals,
                rotation_sense_test_scope=SENSE_SCOPE, evidence=evidence)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--replay-sense"]:
        _, base, job = sys.argv[1:]
        print(json.dumps(replay_sense(Path(base), job), indent=2, allow_nan=False))
        sys.exit(0)
    base, manifest = sys.argv[1:]
    result, sky = run(Path(base), json.loads(Path(manifest).read_text()))
    for name, data in (("joint.json", result), ("projected-l12.json", sky)):
        with open(name, "x") as f:
            print(json.dumps(data, indent=2, allow_nan=False), file=f)
