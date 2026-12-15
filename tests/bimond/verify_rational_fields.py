"""Native rational BIMOND field audit at the pre-drift particle epoch."""
import numpy as np
from rational_reference import solve
from verify_bimond_two_sector import A0_CODE, deposit, interpolate
from analyze_qumond_spherical_reference import (
    A0_CGS, UNITS_LENGTH_CM, UNITS_DENSITY_CGS, UNITS_TIME_S, fourth_order_force, periodic_poisson,
)


def sum_metrics(ordinary, twin, expected, *, stencil_scale=0.):
    """Test the Newtonian sum without normalizing by either sector separately."""
    signal = float(np.linalg.norm(expected))
    scale = float(np.linalg.norm(ordinary) + np.linalg.norm(twin))
    residual = float(np.linalg.norm((ordinary+twin)-expected))
    floor = 128*np.finfo(float).eps*max(scale, stencil_scale)
    if not np.isfinite([signal, scale, residual, stencil_scale]).all() or residual > 1.e-7*signal + floor:
        raise ValueError(f"Newtonian force sum mismatch {residual} for signal {signal}")
    resolved = signal > 0 and floor <= 1.e-7*signal
    return dict(signal_l2=signal, sector_scale_l2=scale, residual_l2=residual,
                stencil_l2=float(stencil_scale), roundoff_allowance=float(floor), resolved=bool(resolved),
                relative_error=residual/signal if resolved else None)


def force_sum(ordinary, twin, total, position, types):
    """Sample both accelerations at each pre-drift position, regardless of tag."""
    expected = fourth_order_force(total, 1/total.shape[0])
    report = {"mesh": sum_metrics(ordinary, twin, expected)}
    for name, tag in (("ordinary_sites", 1), ("twin_sites", 30)):
        sites = position[types == tag]
        fields = (ordinary, twin, expected)
        # CIC weights are nonnegative. Bound cancellation inside the stencil
        # before testing cancellation between the two interpolated vectors.
        scale = sum(np.linalg.norm(interpolate(sites, abs(field))) for field in fields)
        report[name] = sum_metrics(*(interpolate(sites, field) for field in fields), stencil_scale=scale)
    return report


def check(header, gravity, index, n, position, mass, types):
    for key, value in (("bimond_enabled", 1), ("bimond_nr_schema", 2),
                       ("bimond_twin_matter", 1)):
        if key not in header or np.asarray(header[key]).item() != value:
            raise ValueError(key)
    np.testing.assert_allclose(np.ravel(header["bimond_nr_values"]),
                               [A0_CGS, 1, 1, UNITS_LENGTH_CM, UNITS_DENSITY_CGS,
                                UNITS_TIME_S, 1, 0, 0, 0], rtol=1e-14, atol=0)
    if "bimond_rho_phantom" in gravity or set(types) != {1, 30}:
        raise ValueError("Unexpected phantom source or missing sector")
    cells = tuple(index.reshape(-1, 3).T)
    if index.size != 3*n**3 or np.unique(np.ravel_multi_index(cells, (n,)*3)).size != n**3:
        raise ValueError("Incomplete or repeated mesh")
    result = {}

    def compare(name, reference, tol=1.e-7, scale=None):
        data = np.empty((n,)*3)
        data[cells] = gravity[name][:].reshape(n**3)
        if scale is None:
            scale = np.linalg.norm(reference)
        error = np.linalg.norm(data-reference) / max(scale, 1.e-18)
        if not np.isfinite(error) or error > tol:
            raise ValueError(f"{name} relative error {error}")
        result[name] = float(error)
        return data

    sources = []
    for tag, name in ((1, "ordinary"), (30, "twin")):
        mask = types == tag
        density = deposit(position[mask], mass[mask], n)
        compare("bimond_rho_"+name, density, 1.e-12)
        sources.append(density)
    reference = solve(*sources, 1/n, A0_CODE, tol=1.e-11)
    compare("bimond_phi_difference", reference.difference_potential, 1.e-7)
    total = periodic_poisson(sources[0]+sources[1], 1/n)
    compare("phi", .5*(total+reference.difference_potential))
    compare("bimond_phi_twin", .5*(total-reference.difference_potential))
    measured = []
    for prefix, field in (("f_", reference.ordinary), ("bimond_f_twin_", reference.twin)):
        scale = np.linalg.norm(field)
        measured.append(np.stack([compare(prefix+str(axis), component, scale=scale)
                                  for axis, component in enumerate(field, 1)]))
    result["newtonian_sum"] = force_sum(*measured, total, position, types)
    return result


def drift_flux(position, displacement, mass, n):
    """Time-integrated upper-face CIC flux in density units, XYZ storage."""
    x = position*n - .5
    dx = displacement*n
    if (x.shape != (len(mass), 3) or dx.shape != x.shape or not np.isfinite([x, dx]).all()
            or not np.isfinite(mass).all() or np.any(mass <= 0) or np.max(abs(dx)) > n):
        raise ValueError("Invalid drift or more than one box in one step")
    # Split straight trajectories at all changes of the CIC stencil.
    cuts = [np.zeros(len(x)), np.ones(len(x))]
    for axis in range(3):
        speed, start = dx[:, axis], x[:, axis]
        for j in range(int(np.ceil(abs(speed).max()))):
            boundary = np.where(speed > 0, np.floor(start)+1+j, np.ceil(start)-1-j)
            t = np.divide(boundary-start, speed, out=np.ones_like(speed), where=speed != 0)
            cuts.append(np.clip(t, 0., 1.))
    times = np.sort(cuts, axis=0)
    flux = np.zeros((3, n, n, n))
    for lower, upper in zip(times[:-1], times[1:]):
        use = upper > lower
        if not use.any():
            continue
        delta = dx[use]*(upper-lower)[use, None]
        mid = x[use] + dx[use]*(.5*(upper+lower))[use, None]
        left = np.floor(mid).astype(int)
        fraction = mid-left
        for axis in range(3):
            a, b = [k for k in range(3) if k != axis]
            for i, j in np.ndindex(2, 2):
                cell = left.copy()
                cell[:, a] += i
                cell[:, b] += j
                # Integral of the product of the two linear transverse weights.
                sa, sb = 2*i-1, 2*j-1
                weight = (1-i+sa*fraction[:, a])*(1-j+sb*fraction[:, b])
                weight += sa*sb*delta[:, a]*delta[:, b]/12
                np.add.at(flux[axis], tuple((cell % n).T), mass[use]*n**3*delta[:, axis]*weight)
    return flux


def check_transport(position, displacement, final, mass, types, n):
    """Check independent sector continuity and the source of the difference solve."""
    changes, predictions = [], []
    peak = 0.
    for tag in (1, 30):
        m = types == tag
        flux = drift_flux(position[m], displacement[m], mass[m], n)
        predictions.append(sum(np.roll(face, 1, axis=k)-face for k, face in enumerate(flux)))
        before = deposit(position[m], mass[m], n)
        after = deposit(final[m], mass[m], n)
        peak = max(peak, before.max(), after.max())
        changes.append(after-before)
    report = {}
    for name, weights in (("ordinary", (1, 0)), ("twin", (0, 1)), ("difference", (1, -1))):
        observed, predicted = (weights[0]*v[0]+weights[1]*v[1] for v in (changes, predictions))
        error = float(abs(observed-predicted).max())
        scale = float(abs(observed).max())
        if not np.isfinite(error) or error > 1.e-10*peak:
            raise ValueError(f"{name} drift continuity error {error}")
        report[name] = dict(change_max=scale, error_max=error, error_over_peak=float(error/peak))
    return report


def kick_response(position, velocity, acceleration, dt, old_dt, final, mass, types, n):
    """Separate the count change caused by this kick from free streaming."""
    if (not np.isfinite([dt, old_dt]).all() or dt <= 0 or old_dt < 0
            or set(types) != {1, 30}):
        raise ValueError("Invalid rational kick step or sectors")
    stream = dt*velocity
    extra = .5*dt*(old_dt+dt)*acceleration
    free = (position+stream) % 1.
    # The second leg joins two endpoints. Its flux is not the native
    # time history of the current, but its divergence is path independent.
    response = check_transport(free, extra, final, mass, types, n)
    streaming = check_transport(position, stream, free, mass, types, n)
    return dict(streaming=streaming, kick_at_fixed_drift_time=response)
