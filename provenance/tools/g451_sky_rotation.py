"""Project cool gas at resolved G451 radii onto inclined stellar-frame rings."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_galaxy_figure import stellar_mass, surface_archive, surface_mass
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from rar_zoom_gas_rotation import ideal_gas_gamma, euler_primitives
from rar_zoom_matched_rar import empirical_log_g
from ramses_snapshot_units import M_PER_KPC, physical_units

INCLINATIONS = (45, 60, 75)
AZIMUTHS = tuple(range(0, 360, 45))
TEMPERATURE_MAX_K = 2e4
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


def add_projected(gram, rhs, quality, frame, edges, position, velocity, mass, width, hubble):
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
    rings = np.searchsorted(edges, sky_r, side="right")-1
    for i, dr in enumerate(np.diff(edges)):
        pick = rings == i
        if not pick.any():
            continue
        w = mass[pick]
        r = sky_r[pick]
        design = np.column_stack((np.ones(len(w)), x[pick]/r, sky_y[pick]/r))
        weighted = design.T*w
        gram[i] += weighted @ design
        rhs[i] += weighted @ projected[pick]
        total = w.sum()
        quality[i] += (w@w, total if np.sqrt(3)*width/c > dr else 0., len(w))


def summarize_ring(gram, rhs, quality):
    total = gram[0, 0]
    if total == 0:
        return dict(status="no_cool_hydrogen")
    neff = total**2 / quality[0]
    coarse = quality[1] / total
    eig = np.linalg.eigvalsh(gram)
    entry = dict(cool_hydrogen_msun=float(total), effective_leaves=float(neff),
                 leaves=int(quality[2]), coarse_mass_fraction=float(coarse))
    if eig[0] <= .01*eig[-1]:
        return dict(entry, status="insufficient_azimuthal_support")
    _, cosine, sine = np.linalg.solve(gram/total, rhs/total)
    return dict(entry, status="ok" if neff >= 8 and coarse <= .1 else "underresolved",
                azimuthal_only_kms=float(cosine[0]), peculiar_kms=float(cosine[1]),
                hubble_kms=float(cosine[2]), projected_kms=float(cosine[1]+cosine[2]),
                sine_first_harmonic_kms=float(sine[1]+sine[2]))


def measure(snapshot, group, edges, aperture, *, map_edges=None):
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
    gram = np.zeros((len(views), nr, 3, 3))
    rhs = np.zeros_like(gram)
    quality = np.zeros((len(views), nr, 3))
    mass_maps = None
    coarse_cool_mass = 0.
    with h5py.File(snapshot, "r") as handle:
        h = handle["header"].attrs
        a, box, h0, om, ok, ol = (h[k].item() for k in
                                  ("aexp", "boxlen_ini", "h0", "omega_m", "omega_k", "omega_l"))
        units = physical_units(snapshot, a, box, h0, om)
        hubble = h0 * np.sqrt(om/a**3 + ok/a**2 + ol) / 1000.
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
                add_projected(gram[j], rhs[j], quality[j], frame, edges, pos, vel, mass, width, hubble)
    rows = []
    for j, (inc, pa) in enumerate(views):
        rings = [summarize_ring(g, b, w) for g, b, w in zip(gram[j], rhs[j], quality[j], strict=True)]
        rows.append(dict(inclination_deg=inc, azimuth_deg=pa, rings=rings))
    result = dict(aperture_proper_kpc=float(aperture), hubble_kms_kpc=float(hubble), views=rows)
    if mass_maps is not None:
        cool_mass = mass_maps["cool_hydrogen"].sum()
        result.update(mass_maps=mass_maps,
                      map_coarse_cool_mass_fraction=float(coarse_cool_mass / cool_mass) if cool_mass else None)
    return result


def paired_views(paths, report, *, maps=False):
    rings = report["common_streaming_rings"]
    if not rings:
        return dict(status="no_common_stellar_streaming", stage=report["stage"])
    radii = np.asarray(report["proper_radii_kpc"], dtype=float)
    middle = np.sqrt(radii[1:]*radii[:-1])
    edges = np.r_[radii[0]**2/middle[0], middle, radii[-1]**2/middle[-1]]
    aperture = 2*radii[-1]
    map_edges = np.linspace(-radii[-1], radii[-1], 129) if maps else None
    measured = {m: measure(paths[m], row["group"], edges, aperture, map_edges=map_edges)
                for m, row in report["models"].items()}
    matched = []
    for ring in rings:
        radius = ring["radius_kpc"]
        j, = np.flatnonzero(radii == radius)
        per_inclination = []
        for inc in INCLINATIONS:
            residuals, speeds, support = {}, {}, {}
            for model, row in report["models"].items():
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
    result = dict(stage=report["stage"], radii_kpc=radii.tolist(), annulus_edges_kpc=edges.tolist(),
                  status="evaluated", temperature_over_mu_max_k=TEMPERATURE_MAX_K,
                  models=measured, common_streaming_rings=matched,
                  weight="Hydrogen mass in cool gas with T/mu <= 20,000 K.",
                  scope="Zero-width beam at known stellar geometry, with cool hydrogen mass as the emission proxy.")
    if map_edges is not None:
        result.update(map_edges_proper_kpc=map_edges.tolist(),
                      map_scope="Stellar particles and cool hydrogen at AMR leaf centres, in each stellar plane.")
    return result


def main(snapshots, native, map_archive=None):
    stage, left, right = Path(snapshots).read_text().split()
    report = json.loads(Path(native).read_text())
    if stage != report["stage"]:
        raise ValueError("The native and projected analyses must use the same epoch")
    paths = {"l": Path(left), "q": Path(right)}
    if any(paths[m].resolve() != Path(row["snapshot"]) for m, row in report["models"].items()):
        raise ValueError("The native and projected analyses must use the same snapshots")
    projected = paired_views(paths, report, maps=map_archive is not None)
    if map_archive is not None and projected["status"] == "evaluated":
        surface_archive(map_archive, projected)
    print(json.dumps(projected, allow_nan=False, indent=2))


if __name__ == "__main__":
    main(*sys.argv[1:])
