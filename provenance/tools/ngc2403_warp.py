"""Bounds for unrestricted outer velocities and independent inclination changes."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import lsq_linear


def projection(r, covariance, gap, labels=None):
    """Whiten and remove a trend per group and one shared model direction."""
    labels = np.zeros(len(r), int) if labels is None else labels
    x = np.log10(r)
    columns = [v for j in np.unique(labels) for v in (labels == j, (labels == j)*x)]
    design = np.column_stack(columns + [gap])
    lower = np.linalg.cholesky(covariance)
    whitener = solve_triangular(lower, np.eye(len(r)), lower=True)
    u, s, _ = np.linalg.svd(whitener @ design, full_matrices=True)
    rank = np.count_nonzero(s > s[0]*np.finfo(float).eps*max(design.shape))
    return u[:, rank:].T @ whitener


def outer_bound(r, covariance, residual, gap, cutoff=12.):
    inner = r < cutoff
    if min(inner.sum(), (~inner).sum()) < 1 or inner.sum() < 4:
        raise ValueError("Insufficient radial coverage")
    full = projection(r, covariance, gap)
    y = full @ residual
    outer = full[:, ~inner]
    shift = np.linalg.lstsq(outer, -y, rcond=None)[0]
    corrected = y + outer @ shift
    # Marginal covariance, never a principal submatrix of the precision.
    cov = covariance[np.ix_(inner, inner)]
    keep = projection(r[inner], cov, gap[inner])
    binned = projection(r[inner], cov, gap[inner], np.floor(r[inner]/4))
    exact = np.linalg.norm(keep @ residual[inner])**2
    relaxed = np.linalg.norm(binned @ residual[inner])**2
    np.testing.assert_allclose(corrected @ corrected, exact, atol=1.e-8, rtol=1.e-9)
    if relaxed > exact+1.e-8 or exact > y@y+1.e-8:
        raise ArithmeticError("Non-nested residuals")
    return dict(inner_rings=int(inner.sum()), full_chi2=y@y, inner_chi2=exact,
                inner_rank=len(keep), binned_chi2=relaxed, binned_rank=len(binned))


def log_tolerance(transform, residual, target=60.):
    """Bracket the smallest uniform log-acceleration error giving squared norm <= target."""
    y = transform @ residual
    radius = np.sqrt(target)
    if not np.isfinite(radius) or radius <= 0 or not np.isfinite(y).all():
        raise ValueError("Invalid reference or residual")
    if np.linalg.norm(y) <= radius:
        return 0., 0.
    lo, hi = 0., float(np.max(abs(residual)))
    # At hi the whole residual can be cancelled. At every trial, a feasible
    # correction bounds the norm above and a unit vector bounds it below.
    for _ in range(60):
        if hi-lo <= 1.e-9:
            return lo, hi
        mid = (hi+lo)/2
        fit = lsq_linear(transform, -y, bounds=(-mid, mid), method="bvls", tol=1.e-13)
        if not fit.success:
            raise ArithmeticError("Box fit failed")
        rem = y + transform @ np.clip(fit.x, -mid, mid)
        norm = np.linalg.norm(rem)
        if norm <= radius:
            hi = mid
        else:
            direction = rem/norm
            slope = np.linalg.norm(transform.T @ direction, ord=1)
            if slope <= 0:
                raise ArithmeticError("No correction direction")
            # u.y - h ||T^T u||_1 <= ||y + T x|| for every |x_i| <= h.
            lo = max(lo, (direction @ y-radius)/slope)
            if lo > hi+1.e-12:
                raise ArithmeticError("Inconsistent tolerance bounds")
            lo = min(lo, hi)
    raise ArithmeticError("Unresolved tolerance bracket")


def angle_deg(h, inc=63.):
    """Invert log10(sin(i+a)/sin(i-a)) while the upper angle stays below 90."""
    angle = np.rad2deg(np.arctan(np.tan(np.deg2rad(inc))*np.tanh(h*np.log(10)/2)))
    if inc+angle > 90:
        # The smallest correction saturates at edge-on inclination.
        angle = inc-np.rad2deg(np.arcsin(10.**(-h)))
    return angle


def warp_bounds(rings, haloes):
    from ngc2403_joint_shape import model_profiles, ring_covariances
    r, speed, error, profiles = model_profiles(rings, haloes)
    observed = 2*np.log10(speed)-np.log10(r)
    for length, covariance in ring_covariances(r, 2*error/(speed*np.log(10))).items():
        for ml, ds, dc, q, n in profiles:
            result = outer_bound(r, covariance, observed-n, q-n)
            transform = projection(r, covariance, q-n)
            if result["inner_rings"] != 46 or len(transform) != 61:
                raise ValueError("Unexpected NGC 2403 sampling or rank")
            lo, hi = log_tolerance(transform, observed-n)
            yield dict(stellar_ml=ml, stellar_offset_dex=ds, concentration_offset_dex=dc,
                       correlation_length_kpc=length, **result, target_chi2=60.,
                       log_halfwidth_lo=lo, log_halfwidth_hi=hi,
                       angle_lo_deg=angle_deg(lo), angle_hi_deg=angle_deg(hi))
