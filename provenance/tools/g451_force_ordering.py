"""Separate a change of gravitational prescription from the projected G451 contrast."""
import numpy as np

from g451_equal_acceleration import FINE, MODELS, interpolate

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


def tracks(pair, two_views, log_bounds):
    """Build endpoint pairs. The same LCDM mesh enters all its force differences."""
    l, q = (pair[model] for model in MODELS)
    left, right = (np.stack([sample[m] for sample in two_views], axis=-1) for m in MODELS)
    # Axes are Q view, Q mesh, L view, L mesh and interval endpoint.
    projected = right[:,:,None,None,:] - left[None,None,:,:,:]
    if not np.isfinite(projected).all():
        raise ValueError("Invalid projected accelerations")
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
