"""Gas kinematics and thermal pressure at the same leaves as zoom ring forces."""

import numpy as np

from ramses_snapshot_units import M_PER_KPC


def read_gas(handle, levels, rows, take_cells):
    """Read conservative Euler variables in the original simulation frame."""
    if {"mhd_ct_layout", "cosmic_ray_values", "dust_energy_field_index"}.intersection(handle["header"].attrs):
        raise ValueError("Unsupported extra energy in ideal-gas snapshot")
    gamma = float(np.asarray(handle["header"].attrs["gamma"]).item())
    if not np.isfinite(gamma) or gamma <= 1:
        raise ValueError("Invalid ideal-gas gamma")
    state = np.empty((len(rows), 5))
    for level in np.unique(levels):
        idx = levels == level
        shape = handle[f"amr/level_{level}/son_flag"].shape
        for j in range(5):
            dataset = handle[f"hydro/level_{level}/uold_{j+1}"]
            if dataset.shape != shape:
                raise ValueError("Hydro and AMR cell arrays differ")
            state[idx, j] = take_cells(dataset, rows[idx])
    if not np.isfinite(state).all() or np.any(state[:, 0] <= 0):
        raise ValueError("Missing gas or invalid density")
    rho = state[:, 0]
    velocity = state[:, 1:4] / rho[:, None]
    # Subtract the kinetic energy before transforming to the galaxy frame.
    pressure = (gamma - 1.) * (state[:, 4] - .5 * np.sum(velocity * state[:, 1:4], axis=1))
    if not np.isfinite(pressure).all() or np.any(pressure <= 0):
        raise ValueError("Invalid thermal pressure in ideal-gas snapshot")
    return rho, velocity, pressure, gamma


def gas_rings(gas, velocity_unit_kms, systemic_kms, radii, radial, tangent, normal, inward):
    """Use uniform azimuths at each (height, radius), not a volume average."""
    rho, velocity, pressure, _ = gas
    systemic = np.asarray(systemic_kms, dtype=float)
    if systemic.shape != (3,) or not np.isfinite(systemic).all():
        raise ValueError("Provide a finite Cartesian peculiar velocity in km/s")
    if len(radii) < 3 or not np.all(np.diff(radii) > 0):
        raise ValueError("Gas pressure requires at least three strictly increasing radii")
    rho = rho.reshape(inward.shape)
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
    result = []
    for i, j in np.ndindex(rotation.shape):
        interior = 0 < j < len(radii)-1
        result.append(dict(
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
    return result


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
            result.append(row)
    return result
