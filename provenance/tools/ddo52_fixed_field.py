"""Stage and audit prospective fixed-field predictions for DDO 52."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path
import shutil
from string import Template

import numpy as np
from scipy.optimize import brentq
from scipy.special import hyp2f1

from analyze_qumond_spherical_reference import (A0_CGS, FOURPI, MSUN_G, UNITS_TIME_S,
    discrete_phantom_density, discrete_reference, read_uniform_gravity_fields)
from ddo154_fixed_field import GRID_CAPACITY, KPC_CM, MODELS, check_units, disc_plane_force_components
from ddo154_hi_force import write_csv
from ngc2403_cpu512_radial_holdout import M_PER_KPC, nfw_f, sha256
from ngc2403_external_halo import DARK_FRACTION, G, dm_v2, halo_parameters
from ngc2403_radial_contrast import contrast_weights


TOOLS = Path(__file__).resolve().parent
RESULTS = TOOLS.parent / "results"
MAPS = RESULTS / "ddo52_disc_map_20261203"
LIGHT = RESULTS / "ddo52_stellar_source_20261203/summary.json"
REDUCTIONS = ("natural", "robust")
LEVEL = 8
PRIMARY = (36, 72, 108)  # arcsec, one third, two thirds and all of the kinematic extent
AZIMUTH_SELECTIONS = ("full_ring", "positive_major_axis", "negative_major_axis")
DC14_OVERDENSITY = 92.8  # Relative to the critical density, using the project's H0.


def integrated_density(x, alpha, beta, gamma):
    """Integral of the dimensionless DC14 density times radius squared, from 0 to x."""
    power = 3 - gamma
    return (x**power / power
            * hyp2f1(power / alpha, (beta - gamma) / alpha, 1 + power / alpha, -(x**alpha)))


def dc14_dm_v2(radius, stellar_mass, m200, r200, c200):
    """Predict the dark-only force-equivalent squared speed from the same DMO parent as NFW."""
    # Find the outer aperture on the unmodified, total-equivalent NFW halo.
    nfw_scale = r200 / c200
    nfw_norm = nfw_f(c200)

    def overdensity(concentration):
        return 200 * nfw_f(concentration) / nfw_norm * (c200 / concentration)**3

    cvir = brentq(lambda c: overdensity(c) - DC14_OVERDENSITY, c200, 3 * c200)
    rvir = cvir * nfw_scale
    dark_mass = DARK_FRACTION * m200 * nfw_f(cvir) / nfw_norm
    # DC14 Table 1 tabulates dark mass inside the halo's virial aperture.
    efficiency = np.log10(stellar_mass / dark_mass)
    if not -4.1 < efficiency < -1.3:
        raise ValueError(f"Stellar-to-dark mass ratio outside DC14 calibration: {efficiency}")
    a = 10**(efficiency + 2.33)
    g = 10**(efficiency + 2.56)
    alpha = 2.94 - np.log10(a**-1.08 + a**2.29)
    beta = 4.23 + 1.34 * efficiency + 0.26 * efficiency**2
    gamma = -0.06 + np.log10(g**-0.68 + g)
    concentration_boost = 1 + 0.00003 * np.exp(3.4 * (efficiency + 4.5))
    r_minus_two = rvir / (cvir * concentration_boost)
    scale = r_minus_two * ((beta - 2) / (2 - gamma))**(1 / alpha)
    normalization = integrated_density(rvir / scale, alpha, beta, gamma)
    enclosed = dark_mass * integrated_density(radius / scale, alpha, beta, gamma) / normalization
    if np.any(~np.isfinite(enclosed)) or np.any(enclosed <= 0):
        raise ValueError("Invalid enclosed mass in the DC14 prediction")
    parameters = dict(dc14_r92p8c_kpc=rvir, dc14_mdark_at_r92p8c_msun=dark_mass,
                      dc14_log_stellar_to_dark_mass=efficiency, dc14_alpha=alpha, dc14_beta=beta,
                      dc14_gamma=gamma, dc14_r_minus_two_kpc=r_minus_two, dc14_scale_kpc=scale)
    return G * enclosed / radius, parameters


def setup(root, meta):
    source = meta["source"]
    template = Template((TOOLS / "ddo154_fixed_field.nml.in").read_text())
    heights = np.array(source["exponential_heights_kpc"]) / source["box_kpc"]
    for weighting in REDUCTIONS:
        archive = MAPS / f"{weighting}_disc_map_code.dat.gz"
        if sha256(archive) != meta["gas"][weighting]["packed_map_sha256"]:
            raise ValueError(f"Unexpected DDO 52 map for {weighting}")
        for model in MODELS:
            case = root / weighting / model
            case.mkdir(parents=True)
            with gzip.open(archive, "rb") as packed, (case / "disc_map_code.dat").open("xb") as unpacked:
                shutil.copyfileobj(packed, unpacked)
            effective = template.substitute(mond=".true." if model == "qumond" else ".false.",
                gravity_type=source["gravity_type"], profiles=",".join(format(v, ".17e") for v in heights),
                level=LEVEL, ngridtot=GRID_CAPACITY[LEVEL], unit_length=source["unit_length_cm"],
                unit_density=source["unit_density_g_cm3"], unit_time=UNITS_TIME_S, external_field="0.0,0.0,0.0")
            (case / "effective.nml").write_text(effective)


def density_reference(path, source, cells, masses, *, stellar_scale=1., box_scale=1.):
    """Average the piecewise constant map by rectangle intersections on each horizontal axis."""
    if not np.isfinite(stellar_scale) or stellar_scale <= 0:
        raise ValueError("Stellar density scale must be finite and positive")
    if not np.isfinite(box_scale) or box_scale < 1:
        raise ValueError("The reference box cannot be smaller than the prepared box")
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        if stream.readline().strip() != "LAGRAMSES_DISC_MAP_V1":
            raise ValueError("Unexpected map version")
        n, step = stream.readline().split()
        n, step = int(n), float(step)
        if n != source["pixels_per_axis"] or step != source["step_kpc"]/source["box_kpc"]:
            raise ValueError("Map geometry disagrees with manifest")
        surface = np.loadtxt(stream).reshape(n, n, 2)
    # The physical surface density is unchanged. Its code unit is rho_unit * L_unit.
    surface /= box_scale
    surface[:, :, 0] *= stellar_scale
    step /= box_scale
    dx = 1 / cells
    edges = (np.arange(cells + 1) - cells/2) * dx
    pixel_edges = (np.arange(n + 1) - n/2) * step
    overlap = np.maximum(0, np.minimum(edges[1:, None], pixel_edges[None, 1:]) -
                         np.maximum(edges[:-1, None], pixel_edges[None, :-1])) / dx
    unit_mass = source["unit_density_g_cm3"] * (source["unit_length_cm"] * box_scale)**3 / MSUN_G
    density = np.zeros((cells, cells, cells))
    mid_z = (edges[1:] + edges[:-1])/2
    for component, h in enumerate(source["exponential_heights_kpc"]):
        height = h / (source["box_kpc"] * box_scale)
        vertical = np.exp(-(np.abs(mid_z)-dx/2)/height)*(-np.expm1(-dx/height))/(2*dx)
        # Input row order [y,x] becomes snapshot order [x,y,z].
        sigma = overlap @ surface[:, :, component].T @ overlap.T
        mass = sigma.sum()*dx**2 * vertical.sum()*dx * unit_mass
        np.testing.assert_allclose(mass, masses[component]*(-np.expm1(-.5/height)), rtol=1e-11)
        density += sigma[:, :, None] * vertical
    return density


def ring_accelerations(force, radii, source):
    inward, tangential = disc_plane_force_components(force, radii, source)
    to_si = source["unit_length_cm"] / (100 * UNITS_TIME_S**2)
    radial = azimuthal_medians(inward) * to_si
    return radial, np.std(inward, axis=1) * to_si, np.sqrt((tangential**2).mean(axis=1)) * to_si


def azimuthal_medians(inward):
    """Return full-ring and opposite major-axis sector medians."""
    cosine = np.cos(2 * np.pi * np.arange(inward.shape[1]) / inward.shape[1])
    edge = np.cos(np.pi / 6)
    return np.stack([np.median(inward[:, selected], axis=1)
                     for selected in (np.ones(cosine.size, dtype=bool), cosine >= edge, cosine <= -edge)])


def contrast(radii, accel):
    if np.any(accel <= 0):
        return None
    _, weights = contrast_weights(np.log10(radii), 1)
    return float(weights[0] @ np.log10(accel))


def halo_predictions(r, primary, stellar, baryon_acceleration, weighting):
    """Add each spherical force to the same Newtonian acceleration at every ring."""
    scenarios = []
    nominal = {}
    # The sphere contributes the same inward acceleration at every azimuth of a ring.
    for ds, dc in product((-.15, 0., .15), (-.11, 0., .11)):
        m200, r200, c200 = halo_parameters(stellar, ds, dc)
        halo = dm_v2(r, m200, r200, c200) * 1e6 / (r*M_PER_KPC)
        total = baryon_acceleration + halo
        response_v2, response = dc14_dm_v2(r, stellar, m200, r200, c200)
        response_total = baryon_acceleration + response_v2 * 1e6 / (r * M_PER_KPC)
        response_min_r = 0.01 * response["dc14_r92p8c_kpc"]
        primary_calibrated = np.all((response_min_r < r[primary]) & (r[primary] < response["dc14_r92p8c_kpc"]))
        scenarios.append(dict(weighting=weighting, stellar_offset_dex=ds, concentration_offset_dex=dc,
            m200c_msun=m200, r200c_kpc=r200, c200=c200, primary_contrast_dex=contrast(r[primary],total[primary]),
            g_outer_m_s2=total[-1], **response,
            dc14_primary_within_fit_radius=primary_calibrated,
            dc14_primary_contrast_dex=contrast(r[primary], response_total[primary]) if primary_calibrated else None,
            dc14_g_outer_m_s2=response_total[-1]))
        if ds == dc == 0:
            nominal["nfw_plus_baryons"] = total
            nominal["dc14_plus_baryons"] = response_total
            nominal_rvir = response["dc14_r92p8c_kpc"]
    return nominal, scenarios, nominal_rvir


def check_poisson_source(potential, source, dx):
    """Compare the periodic seven-point Laplacian with the mean-free source in every cell."""
    if potential.ndim != 3 or potential.shape != source.shape or dx <= 0:
        raise ValueError("Inconsistent periodic potential and source grids")
    recovered = np.zeros_like(potential)
    for axis in range(3):
        recovered += (np.roll(potential, 1, axis) - potential) + (np.roll(potential, -1, axis) - potential)
    recovered /= FOURPI * dx**2
    expected = source - source.mean()
    norm = np.linalg.norm(expected)
    if not np.isfinite(norm) or norm <= 0:
        raise ValueError("Expected a finite, nonzero spatially varying source")
    residual = recovered - expected
    rms = norm / np.sqrt(source.size)
    relative = np.linalg.norm(residual) / norm
    peak = np.max(np.abs(residual)) / rms
    if not np.isfinite(peak) or max(relative, peak) > 1e-6:
        raise ValueError(f"Periodic Poisson source mismatch: relative L2={relative}, max/RMS={peak}")
    return dict(cells=source.size, source_rms_code=rms, source_mean_code=source.mean(),
                recovered_mean_code=recovered.mean(), relative_l2=relative, max_error_over_source_rms=peak)


def predictions(root, meta):
    source = meta["source"]
    light = json.loads(LIGHT.read_text())
    angles = np.asarray(light["ring_centers_arcsec"])
    np.testing.assert_array_equal(angles, np.arange(9, 109, 9))
    r = angles * light["kpc_per_arcsec"]
    np.testing.assert_allclose(r[-1], meta["geometry"]["last_ring_kpc"], rtol=1e-12)
    primary = [int(np.flatnonzero(angles == a).item()) for a in PRIMARY]
    stellar = light["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
    cells = 2**LEVEL
    a0_code = A0_CGS * UNITS_TIME_S**2 / source["unit_length_cm"]
    rings, scenarios, features, azimuthal, diagnostics = [], [], [], [], {}
    for weighting in REDUCTIONS:
        pair = root / weighting
        maps = [pair / model / "disc_map_code.dat" for model in MODELS]
        if sha256(maps[0]) != sha256(maps[1]):
            raise ValueError("Case maps differ")
        density = density_reference(maps[0], source, cells, [meta["stars"]["mass_msun"],
                                    meta["gas"][weighting]["gas_mass_with_helium_msun"]])
        refs = discrete_reference(density, 1/cells, a0_code)
        fields, sectors, scatter = {}, {}, {}
        for model, reference in zip(MODELS, refs):
            out = pair / model / "output_00001"
            check_units(out, source)
            cube, _, box, mesh = read_uniform_gravity_fields(out / "data_00001.h5", ("f_1", "f_2", "f_3", "phi"))
            force, potential = cube[:3], cube[3]
            if (box, mesh) != (1, cells):
                raise ValueError(f"Unexpected {weighting} {model} grid")
            error = np.linalg.norm(force-reference)/np.linalg.norm(reference)
            if not np.isfinite(error) or error > 1e-6:
                raise ValueError(f"{weighting} {model} force differs from the discrete reference: {error}")
            radial, radial_std, tangential_rms = ring_accelerations(force, r, source)
            fields[model] = radial[0]
            sectors[model] = radial
            scatter[model] = radial_std, tangential_rms
            record = dict(discrete_force_relative_l2=error)
            if model == "newtonian":
                record["baryon_poisson_source"] = check_poisson_source(potential, density, box / mesh)
                phi_n = potential.copy()
                phantom = discrete_phantom_density(force, box / mesh, a0_code)
                del density
            else:
                record["phantom_poisson_source"] = check_poisson_source(potential - phi_n, phantom, box / mesh)
                del phi_n, phantom
            del cube, force, potential
            diagnostics[f"{weighting}/{model}"] = record
        del refs, reference

        nominal, halo_rows, nominal_rvir = halo_predictions(r, primary, stellar, fields["newtonian"], weighting)
        fields.update(nominal)
        scenarios.extend(halo_rows)
        # A spherical halo adds the same acceleration at every azimuth.
        for model, acceleration in nominal.items():
            sectors[model] = sectors["newtonian"] + (acceleration - fields["newtonian"])
            sectors[model][0] = acceleration
        primary_in_dc14 = np.all((.01 * nominal_rvir < r[primary]) & (r[primary] < nominal_rvir))
        for index, selection in enumerate(AZIMUTH_SELECTIONS):
            for model, medians in sectors.items():
                acceleration = medians[index, primary]
                calibrated = model != "dc14_plus_baryons" or primary_in_dc14
                azimuthal.append(dict(weighting=weighting, selection=selection, model=model,
                    g_left_m_s2=acceleration[0], g_centre_m_s2=acceleration[1],
                    g_right_m_s2=acceleration[2],
                    contrast_dex=contrast(r[primary], acceleration) if calibrated else None))
        for model, radial in fields.items():
            in_fit_radius = (0.01 * nominal_rvir < r) & (r < nominal_rvir)
            for i, acceleration in enumerate(radial):
                base = model if model in MODELS else "newtonian"
                rings.append(dict(weighting=weighting, model=model, angle_arcsec=angles[i], radius_kpc=r[i],
                    dc14_within_fit_radius=in_fit_radius[i] if model == "dc14_plus_baryons" else None,
                    g_radial_m_s2=acceleration, force_equivalent_km_s=(np.sqrt(acceleration*r[i]*M_PER_KPC)/1000
                    if acceleration > 0 else None), g_radial_std_m_s2=scatter[base][0][i],
                    g_tangential_rms_m_s2=scatter[base][1][i]))
            for stride in (1, 2, 4):
                triplets, _ = contrast_weights(np.log10(r), stride)
                for t in triplets:
                    if r[t[0]] < 1:
                        continue
                    calibrated = np.all(in_fit_radius[t]) if model == "dc14_plus_baryons" else None
                    features.append(dict(weighting=weighting, model=model, dc14_within_fit_radius=calibrated,
                        left_arcsec=angles[t[0]], centre_arcsec=angles[t[1]], right_arcsec=angles[t[2]],
                        primary=tuple(angles[t]) == PRIMARY,
                        contrast_dex=contrast(r[t], radial[t]) if calibrated is None or calibrated else None))
    write_csv(root / "predicted_rings.csv", rings)
    write_csv(root / "halo_sensitivity.csv", scenarios)
    write_csv(root / "predicted_features.csv", features)
    write_csv(root / "primary_azimuthal_sensitivity.csv", azimuthal)
    (root / "field_checks.json").write_text(json.dumps(diagnostics, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "analyze"))
    parser.add_argument("run_directory", type=Path)
    args = parser.parse_args()
    metadata = json.loads((MAPS / "sources.json").read_text())
    if args.action == "stage":
        setup(args.run_directory, metadata)
    else:
        predictions(args.run_directory, metadata)
