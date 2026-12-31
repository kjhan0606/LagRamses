"""Gas kinematics and thermal pressure at the same leaves as zoom ring forces."""

import numpy as np

from ramses_snapshot_units import M_PER_KPC


def ideal_gas_gamma(handle):
    if {"mhd_ct_layout", "cosmic_ray_values", "dust_energy_field_index"}.intersection(handle["header"].attrs):
        raise ValueError("Unsupported extra energy in ideal-gas snapshot")
    gamma = float(np.asarray(handle["header"].attrs["gamma"]).item())
    if not np.isfinite(gamma) or gamma <= 1:
        raise ValueError("Invalid ideal-gas gamma")
    return gamma


def euler_primitives(state, gamma):
    if not np.isfinite(state).all() or np.any(state[:, 0] <= 0):
        raise ValueError("Missing gas or invalid density")
    rho = state[:, 0]
    velocity = state[:, 1:4] / rho[:, None]
    # Subtract the kinetic energy before transforming to the galaxy frame.
    pressure = (gamma - 1.) * (state[:, 4] - .5 * np.sum(velocity * state[:, 1:4], axis=1))
    if not np.isfinite(pressure).all() or np.any(pressure <= 0):
        raise ValueError("Invalid thermal pressure in ideal-gas snapshot")
    return rho, velocity, pressure



def read_gas(handle, levels, rows, take_cells):
    """Read conservative Euler variables in the original simulation frame."""
    gamma = ideal_gas_gamma(handle)
    state = np.empty((len(rows), 5))
    for level in np.unique(levels):
        idx = levels == level
        shape = handle[f"amr/level_{level}/son_flag"].shape
        for j in range(5):
            dataset = handle[f"hydro/level_{level}/uold_{j+1}"]
            if dataset.shape != shape:
                raise ValueError("Hydro and AMR cell arrays differ")
            state[idx, j] = take_cells(dataset, rows[idx])
    return (*euler_primitives(state, gamma), gamma)


def tracer_kinematics(density, tracer, radial_velocity, azimuthal_velocity):
    """Measure two density-weighted populations that share the cell velocity."""
    result = {}
    for name, weight in (("tagged", tracer), ("untagged", density - tracer)):
        contribution = float(weight.sum())
        row = dict(sampled_density_fraction=contribution / float(density.sum()),
                   mean_vphi_km_s=None, rms_vr_km_s=None, sigma_vphi_km_s=None)
        if contribution > 0:
            weights = weight / contribution
            azimuthal_mean = float(weights @ azimuthal_velocity)
            row.update(mean_vphi_km_s=azimuthal_mean,
                       rms_vr_km_s=float(np.sqrt(weights @ radial_velocity**2)),
                       sigma_vphi_km_s=float(np.sqrt(weights @ (azimuthal_velocity - azimuthal_mean)**2)))
        result[name] = row
    return result


def gas_rings(gas, velocity_unit_kms, systemic_kms, radii, radial, tangent, normal, inward, *,
              heights=None, tracer_density=None):
    """Use uniform azimuths at each (height, radius), not a volume average."""
    rho, velocity, pressure, _ = gas
    systemic = np.asarray(systemic_kms, dtype=float)
    if systemic.shape != (3,) or not np.isfinite(systemic).all():
        raise ValueError("Provide a finite Cartesian peculiar velocity in km/s")
    if len(radii) < 3 or not np.all(np.diff(radii) > 0):
        raise ValueError("Gas pressure requires at least three strictly increasing radii")
    rho = rho.reshape(inward.shape)
    if tracer_density is not None:
        tracer_density = np.asarray(tracer_density, dtype=float).reshape(rho.shape)
        fraction = tracer_density / rho
        if not np.all(np.isfinite(fraction) & (fraction >= -1e-7) & (fraction <= 1 + 1e-7)):
            raise ValueError("Ring gas tracer lies outside the physical density range")
        tracer_density = np.clip(tracer_density, 0., rho)
    velocity = velocity.reshape(*inward.shape, 3) * velocity_unit_kms - systemic
    pressure = pressure.reshape(inward.shape) * velocity_unit_kms**2
    weights = rho / rho.sum(axis=-1, keepdims=True)

    def average(field):
        return np.sum(weights * field, axis=-1)

    vr = np.sum(velocity * radial, axis=-1)
    vt = np.sum(velocity * tangent, axis=-1)
    vz = velocity @ normal
    rotation = average(vt)
    gravity = average(inward) * (radii * M_PER_KPC / 1.e6)
    # R <dP/dR> / <rho> is negative for declining thermal pressure.
    pmean = pressure.mean(axis=-1)
    density = rho.mean(axis=-1)
    support = -radii * np.gradient(pmean, radii, axis=-1) / density
    second = average(vt**2)
    average_vr, average_vz = average(vr), average(vz)
    rms_vr = np.sqrt(average(vr**2))
    variance = average((vt - rotation[..., None])**2)
    # Azimuthally averaged conservative radial momentum equation. Differentiate
    # the fluxes before dividing by density, including the cylindrical R factor.
    rr = np.mean(rho * vr**2, axis=-1)
    rz = np.mean(rho * vr * vz, axis=-1)
    radial_term = -np.gradient(radii * rr, radii, axis=1) / density
    vertical_term = np.full_like(density, np.nan, dtype=float)
    if heights is not None:
        z = np.asarray(heights, dtype=float)
        if (z.shape != (len(density),) or not np.isfinite(z).all()
                or len(np.unique(z)) != len(z)):
            raise ValueError("Require one distinct finite height per plane")
        if len(z) >= 3:
            order = np.argsort(z)
            interior_z = order[1:-1]
            gradient = np.gradient(rz[order], z[order], axis=0)[1:-1]
            vertical_term[interior_z] = -radii * gradient / density[interior_z]
            if not np.isfinite(vertical_term[interior_z]).all():
                raise ValueError("Nonfinite vertical flux gradient")
    result = []
    for i, j in np.ndindex(rotation.shape):
        interior = 0 < j < len(radii)-1
        vertical = np.isfinite(vertical_term[i,j])
        spatial = (second[i,j] + support[i,j] + radial_term[i,j] + vertical_term[i,j]
                   if interior and vertical else None)
        result.append(dict(
            radial_flux_term_km2_s2=float(radial_term[i,j]) if interior else None,
            vertical_flux_term_km2_s2=float(vertical_term[i,j]) if vertical else None,
            spatial_balance_v2_km2_s2=float(spatial) if spatial is not None else None,
            gravity_minus_spatial_balance_km2_s2=(
                float(gravity[i,j]-spatial) if spatial is not None else None),
            mean_density_code=float(density[i,j]),
            mean_pressure_over_mean_density_km2_s2=float(pmean[i,j]/density[i,j]),
            mean_vphi_km_s=float(rotation[i,j]), mean_vr_km_s=float(average_vr[i,j]),
            mean_vz_km_s=float(average_vz[i,j]),
            rms_vr_km_s=float(rms_vr[i,j]),
            variance_vphi_km2_s2=float(variance[i,j]),
            gravity_v2_km2_s2=float(gravity[i,j]),
            gravity_minus_rotation_squared_km2_s2=float(gravity[i,j]-rotation[i,j]**2),
            thermal_support_km2_s2=float(support[i,j]) if interior else None,
            remaining_after_thermal_and_azimuthal_variance_km2_s2=(
                float(gravity[i,j]-second[i,j]-support[i,j]) if interior else None)))
        if tracer_density is not None:
            result[-1]["gas_tracer"] = tracer_kinematics(rho[i, j], tracer_density[i, j], vr[i, j], vt[i, j])
    return result


def bend_budget(rings, weights):
    """Signed streaming minus gravitational bend at fixed radii and baryon reference."""
    keys = ("variance_vphi_km2_s2", "thermal_support_km2_s2", "radial_flux_term_km2_s2",
            "vertical_flux_term_km2_s2", "gravity_minus_spatial_balance_km2_s2")
    labels = ("azimuthal_variance", "thermal", "radial_flux", "vertical_flux", "unclosed")
    gas = [row["gas"] for row in rings]
    if any(row.get(key) is None for row in gas for key in keys):
        return dict(status="missing_terms")
    terms = np.array([[row[key] for row in gas] for key in keys], float)
    u = np.array([row["mean_vphi_km_s"]**2 for row in gas], float)
    g = np.array([row["gravity_v2_km2_s2"] for row in gas], float)
    w = np.asarray(weights, float)
    if (w.shape != g.shape or not np.isfinite([u,g,w]).all() or not np.isfinite(terms).all()
            or np.any(np.minimum(g,u) <= 0)):
        raise ValueError("Invalid ring budget")
    # g-u is the sum of signed support and unclosed terms in squared-speed units.
    allowance = 128*np.finfo(float).eps*(g+u+np.sum(abs(terms),axis=0))
    if np.any(abs(terms.sum(axis=0)-(g-u)) > allowance):
        raise ValueError("Gas momentum terms do not close")
    # All terms follow the same straight path between u and g. Use the
    # analytic derivative at equality, including exact cancellations.
    diff = g-u
    close = abs(diff) <= .5*u
    slope = 1/u
    near = close & (diff != 0)
    slope[near] = np.log1p(diff[near]/u[near])/diff[near]
    slope[~close] = (np.log(g[~close])-np.log(u[~close]))/diff[~close]
    pieces = -terms*slope/np.log(10.)
    signed = pieces @ w
    total = float(w @ (np.log10(u)-np.log10(g)))
    error = float(signed.sum()-total)
    if not np.isfinite(pieces).all() or abs(error) > 1.e-11*max(1.,float(np.sum(abs(pieces) @ abs(w)))):
        raise ArithmeticError("Logarithmic ring budget failed")
    out = dict(status="measured", contributions_dex=dict(zip(labels,signed.tolist(),strict=True)),
               ring_contributions_dex=dict(zip(labels,pieces.tolist(),strict=True)),
               streaming_minus_gravity_dex=total, closure_error_dex=error)
    medians = [row.get("inward_force_median_m_s2") for row in rings]
    if all(v is not None and np.isfinite(v) and v>0 for v in medians):
        radii = np.array([row["radius_physical_kpc"] for row in rings])
        median_v2 = np.array(medians)*radii*M_PER_KPC/1.e6
        sampling = float(w @ (np.log10(g)-np.log10(median_v2)))
        out.update(weighted_minus_median_dex=sampling, streaming_minus_median_dex=total+sampling)
    return out


def gas_bends(rings):
    """Contrast the density-weighted gravitational and streaming accelerations."""
    from ngc2403_radial_contrast import STRIDES, contrast_weights

    rows = [r for r in rings if r["height_physical_kpc"] == 0.]
    if not rows:
        return []
    radii = np.array([r["radius_physical_kpc"] for r in rows])
    gravity = np.array([r["gas"]["gravity_v2_km2_s2"] for r in rows])
    rotation = np.array([r["gas"]["mean_vphi_km_s"] for r in rows])
    result = []
    for stride in STRIDES:
        indices, weights = contrast_weights(np.log10(radii), stride)
        for idx, w in zip(indices, weights, strict=True):
            row = dict(stride=stride, radii_kpc=radii[idx].tolist(),
                       touches_center_leaf=any(rows[j]["azimuths_in_center_leaf"] for j in idx))
            if np.any(gravity[idx] <= 0):
                row.update(status="nonpositive_gravity")
            elif not (np.all(rotation[idx] > 0) or np.all(rotation[idx] < 0)):
                row.update(status="zero_or_reversing_rotation")
            else:
                g = float(w @ np.log10(gravity[idx]/radii[idx]))
                v = float(w @ np.log10(rotation[idx]**2/radii[idx]))
                row.update(status="measured", gravity_dex=g, streaming_dex=v,
                           streaming_minus_gravity_dex=v-g)
                row["gas_budget"] = bend_budget([rows[j] for j in idx], w)
            balance = [rows[j]["gas"].get("spatial_balance_v2_km2_s2") for j in idx]
            if None in balance:
                row["spatial_status"] = "missing_gradient"
            elif min(balance) <= 0:
                row["spatial_status"] = "nonpositive_balance"
            elif np.any(gravity[idx] <= 0):
                row["spatial_status"] = "nonpositive_gravity"
            else:
                b = float(w @ np.log10(np.asarray(balance)/radii[idx]))
                g = float(w @ np.log10(gravity[idx]/radii[idx]))
                row.update(spatial_status="measured", spatial_balance_dex=b,
                           spatial_minus_gravity_dex=b-g)
            result.append(row)
    return result
