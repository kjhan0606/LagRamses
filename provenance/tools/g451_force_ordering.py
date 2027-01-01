"""Separate a change of gravitational prescription from the projected G451 contrast."""
import numpy as np

from g451_equal_acceleration import FINE, MODELS, force_response, interpolate

# Numerical tie tolerance in dex. This is not an observational error bar.
TIE = 1.e-12


def simultaneous_sign(endpoints, sign, log_bounds):
    """Intersect strict half spaces for all tracks, before taking any extrema."""
    lines = sign*np.asarray(endpoints, dtype=float).reshape(-1, 2) - TIE
    if not len(lines) or not np.isfinite(lines).all():
        raise ValueError("Expected finite contrast endpoints")
    left, right = lines.T
    if np.any((left <= 0) & (right <= 0)):
        return None
    # Linear interpolation is in log gbar. A track can switch sign inside
    # the segment. Distinct tracks can set the two limits of the intersection.
    def roots(mask):
        return left[mask]/(left[mask]-right[mask])
    lo = float(np.max(roots(left<=0), initial=0.))
    hi = float(np.min(roots(right<=0), initial=1.))
    x, y = np.asarray(log_bounds, dtype=float)
    a, b = x+(y-x)*lo, x+(y-x)*hi
    if b-a <= 16*np.finfo(float).eps*max(abs(x),abs(y),1.):
        return None
    return [float(10.**a),float(10.**b)]


def source_dependence(level_pairs, log_bounds, clean):
    """Compare intrinsic force responses once per level, independently of viewing direction."""
    if not clean:
        return dict(status="coarse_cdm_inside_outer_radius")
    levels = {}
    for level, pair in level_pairs.items():
        segments = tuple(pair[m] for m in MODELS)
        ends = [force_response(segments, [s.weights(x) for s in segments]) for x in log_bounds]
        if any(not end or not all(np.isfinite(v).all() for v in end.values()) for end in ends):
            return dict(status="incomplete_fixed_source_forces", level=level)
        levels[level] = {key: np.stack([end[key] for end in ends], axis=-1) for key in ends[0]}
    result = {}
    count = sum(row["boost_difference"].size // 2 for row in levels.values())
    for key in ("boost_difference", "empirical_difference", "excess_over_empirical",
                "simple_nu_difference", "excess_over_simple_nu"):
        lines = np.concatenate([row[key].reshape(-1, 2) for row in levels.values()])
        result[key] = dict(
            fine_endpoints_dex={level: row[key][FINE, FINE].tolist() for level, row in levels.items()},
            range_dex=[float(lines.min()), float(lines.max())],
            q_above_l_open_gbar_m_s2=simultaneous_sign(lines, 1, log_bounds),
            q_below_l_open_gbar_m_s2=simultaneous_sign(lines, -1, log_bounds))
    return dict(status="evaluated", mesh_pairs_across_levels=count, numerical_tie_dex=TIE,
                **result)


def projected_pairs(two_views):
    """Q view, Q mesh, L view, L mesh and low/high log baryonic acceleration."""
    left, right = (np.stack([sample[m] for sample in two_views], axis=-1) for m in MODELS)
    projected = right[:, :, None, None, :] - left[None, None, :, :, :]
    if not np.isfinite(projected).all():
        raise ValueError("Invalid projected accelerations")
    return left, right, projected


def velocity_tracks(pair, two_views, log_bounds):
    """Return the projected differences and spans of the interpolation weights."""
    _, _, delta = projected_pairs(two_views)
    spans = {}
    for m in MODELS:
        outer, inner = (pair[m].weights(x) for x in log_bounds)
        if not np.all((outer > inner) & (outer <= 1 + TIE) & (inner >= -TIE)):
            raise ValueError("Expected two points on a declining baryonic branch")
        spans[m] = outer - inner
    # The same projected velocity error enters both interpolants of one model.
    width = spans["q"][None, :, None, None] + spans["l"][None, None, None, :]
    return delta.reshape(-1, 2), np.broadcast_to(width, delta.shape[:-1]).ravel()


def largest_common_gap(lines):
    """Maximise the lower envelope of affine signed contrasts on [0,1]."""
    start, end = lines.T
    slope = end - start
    low, high = 0., 1.
    # At any abscissa a minimising line supports the concave envelope
    # from above. Its slope excludes one half of the remaining interval.
    for _ in range(60):
        x = (low + high) / 2
        change = slope[np.argmin(start + x*slope)]
        if change > 0:
            low = x
        elif change < 0:
            high = x
        else:
            break
    gap = float(np.min(start + x*slope))
    # Prefer the midpoint if the maximum is flat to numerical precision.
    middle = float(np.min((start + end) / 2))
    if middle >= gap - TIE and middle > TIE:
        return .5, middle
    return float(x), gap


def velocity_precision(tracks, log_bounds):
    """Conditional sensitivity to fractional errors in the fitted rotation speeds."""
    gaps, spans = (np.concatenate(parts) for parts in zip(*tracks, strict=True))
    lo, hi = log_bounds
    if (not np.isfinite([lo, hi]).all() or not lo < hi or len(gaps) == 0
            or gaps.shape != (len(spans), 2) or spans.shape != (len(gaps),)
            or not np.isfinite(gaps).all() or not np.isfinite(spans).all()
            or np.any(spans <= 0) or np.any(spans > 2 + 2*TIE)):
        raise ValueError("Invalid projected velocity tracks")

    def limit(dex):
        # A fractional shift f can move a difference in log(V^2/R) by
        # 2 log10((1+f)/(1-f)) at fixed radii and fixed baryonic forces.
        return float(np.tanh(np.log(10.) * max(0., dex) / 4))

    change = gaps[:, 0] - gaps[:, 1]
    threshold = 2*np.log10(1.1/.9)
    result = dict(tracks=len(gaps), outer_minus_inner_range_dex=[float(change.min()), float(change.max())],
                  speed_error_test_fraction=.1, equivalent_gap_dex=float(threshold))
    for name, sign in (("q_above_l", 1), ("q_below_l", -1)):
        lines = sign * gaps
        pos, largest = largest_common_gap(lines)
        best = None
        if largest > TIE and simultaneous_sign(lines, 1, log_bounds):
            best = dict(gbar_m_s2=float(10.**(lo + (hi-lo)*pos)), minimum_gap_dex=largest,
                        limiting_fractional_speed_error=limit(largest))
        floor = float(lines.min())
        result[name] = dict(best=best, whole_interval_limit=limit(floor) if floor > TIE else None,
                            open_interval_at_test_error_m_s2=simultaneous_sign(lines-threshold, 1, log_bounds))
    # Take differences within a track before varying beams or sightlines.
    # For each model the response to independent endpoint errors is reduced
    # by the fraction of its native log-gbar interval covered here.
    result["shape"] = None
    for direction, sign in (("q_minus_l_larger_outside", 1), ("q_minus_l_smaller_outside", -1)):
        if np.min(sign*change) > TIE:
            critical = float(np.min(sign * change / spans))
            result["shape"] = dict(direction=direction, limiting_fractional_speed_error=limit(critical),
                                   survives_test_error=bool(np.all(sign*change - spans*threshold > TIE)))
    return result


def tracks(pair, two_views, log_bounds):
    """Build endpoint pairs. The same LCDM mesh enters all its force differences."""
    l = pair["l"]
    left, right, projected = projected_pairs(two_views)

    def corners(segment, field):
        if field is None or not np.isfinite(field).all():
            return None
        return np.stack([np.diag(interpolate(field, segment.weights(x))) for x in log_bounds], axis=-1)

    total = corners(l, l.log_newtonian_total)
    bar = corners(l, l.log_newtonian_baryons)
    alternate = corners(l, l.log_fixed_source)
    if any(x is None for x in (total, bar, alternate)):
        return None
    removed_halo = bar-total
    modified_force = alternate-bar
    fixed = alternate-total
    rest = projected - fixed[None,None,None,:,:]
    # Independently form the remainder from projected-minus-force differences.
    offset_l = left-total
    offset_q = right[:,:,None,:]-alternate[None,None,:,:]
    np.testing.assert_allclose(rest,offset_q[:,:,None,:,:]-offset_l[None,None,:,:,:],
                               rtol=0.,atol=1.e-13)
    components = dict(remove_cdm=removed_halo, change_force_on_baryons=modified_force,
                      fixed_baryon_contrast=fixed, projected=projected, remainder=rest)
    return components


def describe(terms):
    result = {}
    for name, data in terms.items():
        fine = data[FINE] if data.ndim==2 else data[:,FINE,:,FINE,:]
        result[name] = dict(fine_endpoint_pair_median_dex=np.median(fine.reshape(-1,2),axis=0).tolist(),
                            range_dex=[float(data.min()),float(data.max())])
    return result


def ordering(level_pairs, views, log_bounds, clean):
    """Test sign stability on each interval, across both levels and all common inclinations."""
    if not clean:
        return dict(status="coarse_cdm_inside_outer_radius")
    if not views:
        return dict(status="no_shared_projected_inclination")
    rows = []
    all_tracks = []
    for inc, samples in views.items():
        for level, pair in level_pairs.items():
            terms = tracks(pair, samples[level], log_bounds)
            if terms is None:
                return dict(status="incomplete_fixed_source_forces")
            rows.append(dict(inclination_deg=inc, level=level, components=describe(terms)))
            all_tracks.append(terms)
    def lines(key):
        return np.concatenate([t[key].reshape(-1,2) for t in all_tracks])
    full, residual = lines("projected"), lines("remainder")
    bounds = {}
    for label, sign in (("q_above_l",1),("q_below_l",-1)):
        bounds[label] = dict(
            projected=simultaneous_sign(full,sign,log_bounds),
            persists_after_subtraction=simultaneous_sign(np.vstack((full,residual)),sign,log_bounds),
            reverses_after_subtraction=simultaneous_sign(np.vstack((full,-residual)),sign,log_bounds))
    return dict(status="evaluated", numerical_tie_dex=TIE, tracks=len(full),
                open_intervals_gbar_m_s2=bounds, by_inclination_and_level=rows,
                scope="Q minus LCDM in dex. Subtract log10 of QUMOND divided by Newtonian "
                      "total acceleration on the same LCDM cutout with gas, stars and sinks. "
                      "The Newtonian total includes CDM. All common inclinations and independent "
                      "sightlines and source meshes must agree at both resolutions. The remainder "
                      "includes changes in the baryons, boundaries, gas dynamics and projection. "
                      "This subtraction does not predict the dynamics of a re-evolved galaxy.")
