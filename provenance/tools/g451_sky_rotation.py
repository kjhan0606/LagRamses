"""Project cool gas at resolved G451 radii onto inclined stellar-frame rings."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.ndimage import gaussian_filter

from g451_galaxy_figure import stellar_mass, surface_archive, surface_mass
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from rar_zoom_gas_rotation import ideal_gas_gamma, euler_primitives
from rar_zoom_matched_rar import empirical_log_g, streaming_radii_by_model
from ramses_snapshot_units import M_PER_KPC, expansion_rate_kms_per_kpc, physical_units

INCLINATIONS = (45, 60, 75)
AZIMUTHS = tuple(range(0, 360, 45))
TEMPERATURE_MAX_K = 2e4
BEAM_FWHM_KPC = (0., .5, 1.)
FWHM_TO_SIGMA = 1. / (2 * np.sqrt(2. * np.log(2.)))
RADIAL_TOL = 64 * np.finfo(float).eps
RING_METHOD = ("Fit a constant and the cosine and sine coefficients as linear functions of "
               "deprojected radius. Evaluate at the specified baryonic force radius. Require "
               "emission on both sides or a thin ring at that radius. Keep the constant-in-radius "
               "fit for comparison only.")
# RAMSES constants.f90, applied to (P/rho) in (km/s)^2.
KELVIN_PER_KM2_S2 = 1e10 * 1.6605390e-24 / 1.3806490e-16


def leaf_chunks(handle, centre, length, aperture, speed, mass_scale):
    """Yield cool hydrogen mass and peculiar velocities at native leaf centres."""
    h = handle["header"].attrs
    gamma = ideal_gas_gamma(handle)
    first, last = (h[k].item() for k in ("levelmin", "nlevelmax"))
    if not (1 <= first <= last <= 22 and h["nboundary"].item() == 0
            and h["boxlen"].item() == 1 and 0 < aperture < length / 2):
        raise ValueError("Expected a periodic cosmological snapshot and a local aperture")
    chunk = 32768
    for level in range(first, last + 1):
        key = f"level_{level}"
        if key not in handle["amr"]:
            continue
        mesh, gas = handle["amr"][key], handle["hydro"][key]
        width = length / 2**level
        axes = [mesh[f"xg_{i}"] for i in (1, 2, 3)]
        flags = mesh["son_flag"]
        fields = [gas[f"uold_{i}"] for i in (1, 2, 3, 4, 5, 7)]
        if any(ax.shape != axes[0].shape for ax in axes) or any(
                data.shape != (8*len(axes[0]),) for data in (flags, *fields)):
            raise ValueError("Inconsistent AMR and gas arrays")
        for start in range(0, len(axes[0]), chunk):
            span = slice(start, start + chunk)
            octs = np.column_stack([ax[span] for ax in axes])
            relative = ((octs-centre+.5) % 1. - .5) * length
            near = np.linalg.norm(relative, axis=1) <= aperture + np.sqrt(3)*width/2
            if not near.any():
                continue
            cells = slice(8*start, 8*(start+chunk))
            son = flags[cells].reshape(-1, 8)[near]
            if not np.isin(son, (0, 1)).all():
                raise ValueError("Unexpected AMR child flag")
            parent, child = np.nonzero(son == 0)
            index = 8*np.flatnonzero(near)[parent]+child
            xyz = 2*grid_parent_coordinates(octs[near], level)[parent]+CHILD_BITS[child]
            offset = (((xyz+.5)/2**level - centre + .5) % 1. - .5) * length
            inside = np.linalg.norm(offset, axis=1) <= aperture
            if not inside.any():
                continue
            row = index[inside]
            state = np.column_stack([field[cells][row] for field in fields])
            rho, velocity, pressure = euler_primitives(state[:, :5], gamma)
            hydrogen = state[:, 5]
            if not np.all(np.isfinite(hydrogen) & (hydrogen >= 0) & (hydrogen <= (1+1e-7)*rho)):
                raise ValueError("Invalid hydrogen density")
            cold = (pressure/rho * speed**2 * KELVIN_PER_KM2_S2 <= TEMPERATURE_MAX_K) & (hydrogen > 0)
            if cold.any():
                weight = hydrogen[cold] * mass_scale * 8.**-level
                yield offset[inside][cold], speed * velocity[cold], weight, width


def projection(normal, pa, inc):
    """Return axes and inclination for the known stellar plane."""
    e = np.cross(np.eye(3)[np.argmin(abs(normal))], normal)
    e /= np.linalg.norm(e)
    major = np.cos(pa)*e + np.sin(pa)*np.cross(normal, e)
    minor = np.cross(normal, major)
    return major, minor, normal, np.cos(inc), np.sin(inc)


def sky_grid(aperture, fwhm):
    """Pad the sky raster by the support of the widest Gaussian."""
    widths = np.asarray(fwhm, dtype=float)
    if (widths.ndim != 1 or not np.isfinite(widths).all() or (widths < 0).any()
            or not (widths > 0).any() or not np.all(np.diff(widths) > 0) or aperture <= 0):
        raise ValueError("Expected increasing beam widths and a positive aperture")
    step = widths[widths > 0].min() / 8
    # One further pixel contains the source pixel at the aperture boundary.
    half = int(np.ceil((aperture + 5 * widths.max() * FWHM_TO_SIGMA) / step)) + 1
    return np.arange(-half, half+1) * step


def add_sky_moments(cube, pixels, x, y, mass, projected):
    """Bin cool-hydrogen mass and velocity moments in sky coordinates."""
    ix = np.searchsorted(pixels, x, side="right") - 1
    iy = np.searchsorted(pixels, y, side="right") - 1
    if not np.all((0 <= ix) & (ix < cube.shape[2]) & (0 <= iy) & (iy < cube.shape[1])):
        raise ValueError("The emitting cells do not fit inside the sky raster")
    total_velocity = projected[:, 1] + projected[:, 2]
    weights = np.column_stack((mass, mass[:, None] * projected, mass * total_velocity**2))
    np.add.at(cube, (slice(None), iy, ix), weights.T)


def radial_design(r, x, y, reference, weight):
    """First harmonics and their local slopes, centred on the native force sample."""
    d = (r - reference) / reference
    d[np.abs(d) <= RADIAL_TOL] = 0.
    basis = np.column_stack((np.ones_like(r), x/r, y/r))
    return np.column_stack((basis, basis*d[:, None])), (weight[d < 0].sum(), weight[d > 0].sum())


def add_projected(gram, rhs, quality, frame, edges, position, velocity, mass, width, hubble, *, radii, sky=None):
    major, minor, normal, c, s = frame
    x, y, z = position @ major, position @ minor, position @ normal
    sky_y = y - z*s/c
    sky_r = np.hypot(x, sky_y)
    true_r = np.hypot(x, y)
    vx, vy, vz = velocity @ major, velocity @ minor, velocity @ normal
    intrinsic_vphi = np.divide(-y*vx+x*vy, true_r, out=np.zeros_like(x), where=true_r>0)
    azimuthal = np.divide(x*intrinsic_vphi, true_r, out=np.zeros_like(x), where=true_r>0)
    # Divide LOS velocities by sin(i) so the first cosine coefficient is a
    # deprojected rotation speed. Keep the Hubble term as a separate column.
    projected = np.column_stack((azimuthal, vy+vz*c/s, hubble*(y+z*c/s)))
    if sky is not None:
        pixels, cube = sky
        add_sky_moments(cube, pixels, x, sky_y*c, mass, projected)
    rings = np.searchsorted(edges, sky_r, side="right")-1
    for i, dr in enumerate(np.diff(edges)):
        pick = rings == i
        if not pick.any():
            continue
        w = mass[pick]
        r = sky_r[pick]
        design, sides = radial_design(r, x[pick], sky_y[pick], radii[i], w)
        weighted = design.T*w
        gram[i] += weighted @ design
        rhs[i] += weighted @ projected[pick]
        total = w.sum()
        deprojected_velocity = projected[pick, 1] + projected[pick, 2]
        quality[i] += (w@w, total if np.sqrt(3)*width/c > dr else 0., len(w), w @ deprojected_velocity**2,
                       *sides)


def moment_difference(total, explained):
    residual = total - explained
    tolerance = 64 * np.finfo(float).eps * max(abs(total), abs(explained))
    if not np.isfinite(residual) or residual < -tolerance:
        raise ValueError("Inconsistent line-of-sight velocity moments")
    return max(0., residual)


def harmonic_fit(gram, rhs, velocity_second_moment, sin_inc):
    eig = np.linalg.eigvalsh(gram)
    if eig[0] <= .01*eig[-1]:
        return None
    total = gram[0, 0]
    coefficients = np.linalg.solve(gram/total, rhs/total)
    cosine, sine = coefficients[1:3]
    fitted_moment = (coefficients[:, 1] + coefficients[:, 2]) @ (rhs[:, 1] + rhs[:, 2])
    residual = moment_difference(velocity_second_moment, fitted_moment) / total
    return dict(azimuthal_only_kms=float(cosine[0]), peculiar_kms=float(cosine[1]),
                hubble_kms=float(cosine[2]), projected_kms=float(cosine[1]+cosine[2]),
                sine_first_harmonic_kms=float(sine[1]+sine[2]),
                los_fit_residual_rms_kms=float(sin_inc * np.sqrt(residual)))


def fit_at_radius(gram, rhs, second, sin_inc, sides, reference):
    """Separate the annular fit from the estimate at the requested radius."""
    baseline = harmonic_fit(gram[:3, :3], rhs[:3], second, sin_inc)
    mass = gram[0, 0]
    record = dict(radius_kpc=float(reference), mean_emission_radius_kpc=float(reference*(1+gram[0, 3]/mass)),
                  inside_mass_fraction=float(sides[0]/mass), outside_mass_fraction=float(sides[1]/mass))
    if baseline is None:
        return dict(record, status="insufficient_azimuthal_support")
    record["annular_fit_kms"] = baseline["projected_kms"]
    if max(sides) == 0:
        return dict(record, status="ok", radial_fit="at_radius", **baseline)
    if min(sides) <= 0:
        return dict(record, status="unbracketed_radius")
    # Rescale the slope basis by the rms radial offset. This leaves the
    # intercepts unchanged and makes the condition test independent of units.
    rms = np.sqrt(gram[3, 3]/mass)
    scale = np.repeat([1., 1./rms], 3)
    fit = harmonic_fit(gram * np.outer(scale, scale), rhs * scale[:, None], second, sin_inc)
    if fit is None:
        return dict(record, status="insufficient_radial_support")
    return dict(record, status="ok", radial_fit="linear", **fit)


def summarize_ring(gram, rhs, quality, sin_inc, reference):
    total = gram[0, 0]
    if total == 0:
        return dict(status="no_cool_hydrogen")
    neff = total**2 / quality[0]
    coarse = quality[1] / total
    entry = dict(cool_hydrogen_msun=float(total), effective_leaves=float(neff),
                 leaves=int(quality[2]), coarse_mass_fraction=float(coarse))
    fit = fit_at_radius(gram, rhs, quality[3], sin_inc, quality[4:], reference)
    if fit["status"] == "ok" and (neff < 8 or coarse > .1):
        fit["status"] = "underresolved"
    return dict(entry, **fit)


def convolve_moments(cube, pixel_width, fwhm):
    """Convolve mass and velocity moments before forming sky-pixel statistics."""
    if fwhm == 0:
        return cube
    sigma_pixels = fwhm * FWHM_TO_SIGMA / pixel_width
    blurred = gaussian_filter(cube, (0., sigma_pixels, sigma_pixels), mode="constant", truncate=5.)
    if not np.isclose(blurred[0].sum(), cube[0].sum(), rtol=1e-9, atol=0.):
        raise ValueError("The sky raster discards cool-hydrogen mass during convolution")
    return blurred


def beam_rings(cube, pixels, edges, cos_inc, fwhm, native, *, radii):
    pixel_width = pixels[1] - pixels[0]
    flux, azimuthal, peculiar, hubble, second_moment = convolve_moments(cube, pixel_width, fwhm)
    sin_inc = np.sqrt(1. - cos_inc**2)
    centres = (pixels[1:] + pixels[:-1]) / 2
    x, y = np.meshgrid(centres, centres / cos_inc)
    radius = np.hypot(x, y)
    annulus = np.searchsorted(edges, radius, side="right") - 1
    area_beam = 2 * np.pi * (fwhm * FWHM_TO_SIGMA)**2
    rows = []
    for i, before in enumerate(native):
        # A beam may move flux into a ring without native gas coverage.
        if before["status"] != "ok":
            rows.append(dict(status="unresolved_native_projection", unblurred_status=before["status"]))
            continue
        mask = (annulus == i) & (flux > 0)
        weight = flux[mask]
        if not weight.size:
            rows.append(dict(status="no_cool_hydrogen"))
            continue
        r = radius[mask]
        design, sides = radial_design(r, x[mask], y[mask], radii[i], weight)
        effective_area = pixel_width**2 * weight.sum()**2 / (weight @ weight)
        row = dict(cool_hydrogen_msun=float(weight.sum()),
                   projected_minor_axis_ring_width_kpc=float(cos_inc * (edges[i+1] - edges[i])),
                   brightness_effective_beam_areas=float(effective_area/area_beam) if fwhm else None)
        momenta = np.column_stack((azimuthal[mask], peculiar[mask], hubble[mask]))
        total_momentum = momenta[:, 1] + momenta[:, 2]
        centroid_second = total_momentum @ (total_momentum / weight)
        mixture_second = second_moment[mask].sum()
        dispersion = np.sqrt(moment_difference(mixture_second, centroid_second) / weight.sum())
        row["los_bulk_dispersion_rms_kms"] = float(sin_inc * dispersion)
        fit = fit_at_radius((design.T * weight) @ design, design.T @ momenta,
                            centroid_second, sin_inc, sides, radii[i])
        rows.append(dict(row, **fit))
    return rows


def measure(snapshot, group, edges, aperture, *, radii, map_edges=None, beam_widths=()):
    centre = np.array(group["centre_box"], dtype=float)
    normal = np.array(group["kinematics"]["spin_axis"], dtype=float)
    systemic = np.array(group["kinematics"]["bulk_velocity_kms"], dtype=float)
    if any(vec.shape != (3,) or not np.isfinite(vec).all() for vec in (centre, normal, systemic)):
        raise ValueError("Invalid stellar frame")
    if np.linalg.norm(normal) <= 0 or not np.all((0 <= centre) & (centre < 1)):
        raise ValueError("Invalid stellar centre or spin")
    normal /= np.linalg.norm(normal)
    views = [(i, a) for i in INCLINATIONS for a in AZIMUTHS]
    frames = [projection(normal, np.deg2rad(a), np.deg2rad(i)) for i, a in views]
    nr = len(edges)-1
    radii, edges = np.asarray(radii, dtype=float), np.asarray(edges, dtype=float)
    if (nr < 1 or radii.shape != (nr,) or edges.shape != (nr+1,) or not np.isfinite(edges).all()
            or edges[0] <= 0 or not np.all((edges[:-1] < radii) & (radii < edges[1:]))):
        raise ValueError("Every force radius must lie inside its projected annulus")
    gram = np.zeros((len(views), nr, 6, 6))
    rhs = np.zeros((len(views), nr, 6, 3))
    quality = np.zeros((len(views), nr, 6))
    pixels = sky_grid(aperture, beam_widths) if beam_widths else None
    cubes = np.zeros((len(views), 5, len(pixels)-1, len(pixels)-1)) if beam_widths else None
    mass_maps = None
    coarse_cool_mass = 0.
    with h5py.File(snapshot, "r") as handle:
        h = handle["header"].attrs
        a, box, h0, om, ok, ol = (h[k].item() for k in
                                  ("aexp", "boxlen_ini", "h0", "omega_m", "omega_k", "omega_l"))
        units = physical_units(snapshot, a, box, h0, om)
        hubble = expansion_rate_kms_per_kpc(a, h0, om, ol, ok)
        speed = units.box_kpc * M_PER_KPC / (1000. * units.time_seconds)
        if map_edges is not None:
            plane = np.array(projection(normal, 0., 0.)[:2])
            stars = stellar_mass(handle["particles"], centre, units.box_kpc, aperture,
                                 units.mass_msun, plane, map_edges)
            mass_maps = dict(stars=stars, cool_hydrogen=np.zeros_like(stars))
        for pos, vel, mass, width in leaf_chunks(handle, centre, units.box_kpc, aperture,
                                                speed, units.mass_msun):
            if mass_maps is not None:
                layer = surface_mass(pos, mass, plane, map_edges)
                mass_maps["cool_hydrogen"] += layer
                if width > map_edges[1] - map_edges[0]:
                    coarse_cool_mass += layer.sum()
            vel -= systemic
            for j, frame in enumerate(frames):
                sky = (pixels, cubes[j]) if beam_widths else None
                add_projected(gram[j], rhs[j], quality[j], frame, edges, pos, vel, mass, width, hubble,
                              radii=radii, sky=sky)
    rows = []
    for j, (inc, pa) in enumerate(views):
        sin_inc = frames[j][4]
        rings = [summarize_ring(g, b, w, sin_inc, r)
                 for g, b, w, r in zip(gram[j], rhs[j], quality[j], radii, strict=True)]
        rows.append(dict(inclination_deg=inc, azimuth_deg=pa, rings=rings))
    result = dict(aperture_proper_kpc=float(aperture), hubble_kms_kpc=float(hubble), views=rows,
                  los_fit_residual_scope="Mass-weighted line-of-sight residual around the first harmonic fit.")
    if beam_widths:
        result["sky_pixel_proper_kpc"] = float(pixels[1] - pixels[0])
        result["beam_views"] = {
            width: [dict(row, rings=beam_rings(cube, pixels, edges, frame[3], width, row["rings"], radii=radii))
                    for row, cube, frame in zip(rows, cubes, frames, strict=True)]
            for width in beam_widths
        }
    if mass_maps is not None:
        cool_mass = mass_maps["cool_hydrogen"].sum()
        result.update(mass_maps=mass_maps,
                      map_coarse_cool_mass_fraction=float(coarse_cool_mass / cool_mass) if cool_mass else None)
    return result


def summarize_streaming_rings(report, radii, measured):
    support_radii = streaming_radii_by_model(report)
    matched = []
    for radius in sorted(set.union(*support_radii.values())):
        j, = np.flatnonzero(radii == radius)
        per_inclination = []
        for inc in INCLINATIONS:
            residuals, speeds, support = {}, {}, {}
            for model, row in report["models"].items():
                if radius not in support_radii[model]:
                    continue
                native = row["rings"][j]
                reference = empirical_log_g(native["g_bar"]["fine"])
                projected = [view["rings"][j] for view in measured[model]["views"]
                             if view["inclination_deg"] == inc]
                resolved = [fit["projected_kms"] for fit in projected if fit["status"] == "ok"]
                values = [abs(v) for v in resolved if v * native["vphi_kms"] > 0]
                support[model] = dict(total=len(projected), resolved=len(resolved), same_sense=len(values))
                if values:
                    low, middle, high = float(min(values)), float(np.median(values)), float(max(values))
                    speeds[model] = dict(min=low, median=middle, max=high)
                    delta = 2*np.log10(np.asarray(values)*1000.)-np.log10(radius*M_PER_KPC)-reference
                    residuals[model] = dict(views=len(delta), min=float(min(delta)),
                                            median=float(np.median(delta)), max=float(max(delta)))
            difference = None
            if len(residuals) == 2:
                q, l = residuals["q"], residuals["l"]
                difference = dict(min=q["min"]-l["max"], median_difference=q["median"]-l["median"],
                                  max=q["max"]-l["min"])
            per_inclination.append(dict(inclination_deg=inc, residuals_dex=residuals,
                                        projected_speed_kms=speeds, view_support=support,
                                        q_minus_l_dex=difference))
        matched.append(dict(radius_kpc=radius, inclinations=per_inclination))
    return matched


def paired_views(paths, report, *, maps=False, beam_widths=()):
    if not all(streaming_radii_by_model(report).values()):
        return dict(status="no_common_stellar_streaming", stage=report["stage"])
    radii = np.asarray(report["proper_radii_kpc"], dtype=float)
    middle = np.sqrt(radii[1:]*radii[:-1])
    edges = np.r_[radii[0]**2/middle[0], middle, radii[-1]**2/middle[-1]]
    aperture = 2*radii[-1]
    map_edges = np.linspace(-radii[-1], radii[-1], 129) if maps else None
    options = {"beam_widths": beam_widths} if beam_widths else {}
    measured = {m: measure(paths[m], row["group"], edges, aperture, radii=radii, map_edges=map_edges, **options)
                for m, row in report["models"].items()}
    streaming_rings = summarize_streaming_rings(report, radii, measured)
    common = {row["radius_kpc"] for row in report["common_streaming_rings"]}
    matched = [row for row in streaming_rings if row["radius_kpc"] in common]
    result = dict(stage=report["stage"], radii_kpc=radii.tolist(), annulus_edges_kpc=edges.tolist(),
                  status="evaluated", temperature_over_mu_max_k=TEMPERATURE_MAX_K, radial_method=RING_METHOD,
                  models=measured, streaming_rings=streaming_rings, common_streaming_rings=matched,
                  weight="Hydrogen mass in cool gas with T/mu <= 20,000 K.",
                  scope="Zero-width beam at known stellar geometry, with cool hydrogen mass as the emission proxy.")
    if map_edges is not None:
        result.update(map_edges_proper_kpc=map_edges.tolist(),
                      map_scope="Stellar particles and cool hydrogen at AMR leaf centres, in each stellar plane.")
    if beam_widths:
        pixel_widths = {row.pop("sky_pixel_proper_kpc") for row in measured.values()}
        pixel_width, = pixel_widths
        beams = {m: row.pop("beam_views") for m, row in measured.items()}
        series = []
        for width in beam_widths:
            models = {m: dict(views=views[width]) for m, views in beams.items()}
            rings = summarize_streaming_rings(report, radii, models)
            series.append(dict(stage=report["stage"], status="evaluated", radii_kpc=radii.tolist(),
                               beam_fwhm_proper_kpc=width, models=models, streaming_rings=rings,
                               common_streaming_rings=[row for row in rings if row["radius_kpc"] in common]))
        result["beam_rotation"] = dict(
            stage=report["stage"], status="evaluated", sky_pixel_proper_kpc=pixel_width, radial_method=RING_METHOD,
            scope=("Circular sky Gaussians applied to cool-hydrogen mass and velocity moments. "
                   "The zero-FWHM case uses the same pixel grid. Adjacent rings can share resolution elements."),
            los_diagnostics_scope=("Fit residuals measure departure of the velocity centroids from the fitted first "
                                   "harmonic. Bulk dispersion measures velocity mixing inside a sky pixel after "
                                   "applying the beam, using the mass-weighted second velocity moment."),
            series=series,
        )
    return result


def main(snapshots, native, map_archive=None, beam_archive=None):
    stage, left, right = Path(snapshots).read_text().split()
    report = json.loads(Path(native).read_text())
    if stage != report["stage"]:
        raise ValueError("The native and projected analyses must use the same epoch")
    paths = {"l": Path(left), "q": Path(right)}
    if any(paths[m].resolve() != Path(row["snapshot"]) for m, row in report["models"].items()):
        raise ValueError("The native and projected analyses must use the same snapshots")
    projected = paired_views(paths, report, maps=map_archive is not None,
                             beam_widths=BEAM_FWHM_KPC if beam_archive is not None else ())
    if map_archive is not None and projected["status"] == "evaluated":
        surface_archive(map_archive, projected)
    if beam_archive is not None:
        data = projected.pop("beam_rotation", dict(stage=stage, status=projected["status"], series=[]))
        Path(beam_archive).write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
    print(json.dumps(projected, allow_nan=False, indent=2))


if __name__ == "__main__":
    main(*sys.argv[1:])
