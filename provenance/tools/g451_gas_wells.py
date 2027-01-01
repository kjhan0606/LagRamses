"""Search for gas confined to a finite potential well at the G451 density peaks.

The instantaneous threshold uses the saved field and gas enthalpy.
A match at successive outputs is a candidate, not proof of self-binding.
"""
from functools import lru_cache

import numpy as np
from scipy import ndimage
from scipy.integrate import quad
from scipy.spatial import cKDTree

from ramses_snapshot_units import M_PER_KPC, expansion_rate_kms_per_kpc


N = 4096
RADII = (8, 12)
MATCH = 4
GAMMA = 5/3
ADJ = np.ones((3, 3, 3), dtype=bool)


def crop(centre, radius):
    return tuple(slice(i-radius, i+radius+1) for i in centre)


def peaks(density, traced, covered):
    """Require complete coverage even for the smoothing around neighbours."""
    if density.shape != traced.shape or covered.shape != density.shape:
        raise ValueError("Unequal coverage, selection and density grids")
    valid = ndimage.minimum_filter(covered, size=11, mode="constant", cval=0)
    smooth = ndimage.uniform_filter(density, size=3, mode="constant")
    above = traced & valid & (smooth > 1)
    local = above & (smooth == ndimage.maximum_filter(smooth, size=9, mode="constant"))
    strict = []
    for site in np.argwhere(local):
        if np.count_nonzero(smooth[crop(site, 4)] == smooth[tuple(site)]) == 1:
            strict.append(site)
    return strict, dict(traced_cells=int(traced.sum()), covered_cells=int((traced & covered).sum()),
                        searchable_cells=int((traced & valid).sum()), above_mean=int(above.sum()),
                        tied=int(local.sum()) - len(strict), strict_maxima=len(strict))


def barrier(potential):
    """Lowest possible maximum along a 26-connected path from centre to any face."""
    n = len(potential)
    if (n < 3 or n % 2 == 0 or potential.shape != (n, n, n)
            or not np.isfinite(potential).all()):
        raise ValueError("Need a finite odd cube")
    centre = (n//2,)*3
    values = np.unique(potential)
    low, high = np.searchsorted(values, potential[centre]) - 1, len(values)-1
    while high - low > 1:
        mid = (low + high)//2
        groups, _ = ndimage.label(potential <= values[mid], structure=ADJ)
        label = groups[centre]
        exits = any(np.any(np.take(groups, [0, n-1], axis=ax) == label) for ax in range(3))
        if exits:
            high = mid
        else:
            low = mid
    return float(values[high])


def well_offset(potential, limit, centre, d2):
    """Distance to the nearest deepest cell in the connected well below spill."""
    if potential[centre] >= limit:
        return None
    labels, _ = ndimage.label(potential < limit, structure=ADJ)
    basin = labels == labels[centre]
    floor = potential[basin].min()
    return float(np.sqrt(d2[basin & (potential == floor)].min()))


@lru_cache(maxsize=2)
def lattice(radius):
    axis = np.arange(-radius, radius+1, dtype=float)
    xyz = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1)
    d2 = np.sum(xyz**2, axis=-1)
    return xyz, d2, d2 <= 4.


def assess(density, velocity, thermal, dispersion, phi, acceleration, dx, hubble, inward):
    """Use km/s and proper kpc. Inward is -(a''/a) in (km/s)^2/kpc^2."""
    radius = len(phi)//2
    xyz, d2, core = lattice(radius)
    centre = (radius,)*3
    if (phi.shape != core.shape or not all(np.isfinite(a).all() for a in
            (density, velocity, thermal, dispersion, phi, acceleration, dx, hubble, inward))
            or min(dx, hubble, density.min(), thermal.min()) <= 0 or dispersion.min() < 0):
        raise ValueError("Invalid local thermodynamic state or geometry")
    mass = density[core]
    bulk = np.average(velocity[core], axis=0, weights=mass)
    gravity = np.average(acceleration[core], axis=0, weights=mass)
    r = xyz * dx
    proper = velocity - bulk + hubble * r
    kinetic = .5 * (np.sum(proper**2, axis=-1) + dispersion)
    fluid = kinetic + GAMMA * thermal
    peculiar = (phi - phi[centre]) + r @ gravity
    total = peculiar + .5 * inward * dx**2 * d2
    peculiar_limit, total_limit = barrier(peculiar), barrier(total)
    offsets = [well_offset(v, limit, centre, d2) for v, limit in
               ((peculiar, peculiar_limit), (total, total_limit))]
    centred = all(offset is not None and offset <= 2 for offset in offsets)
    # A decelerating homogeneous background alone must never create a detection.
    margin = np.minimum(peculiar_limit - peculiar, total_limit - total) - fluid
    component = np.zeros_like(core)
    if margin[centre] > 0:
        labels, _ = ndimage.label(margin > 0, structure=ADJ)
        component = labels == labels[centre]
    fraction = float(mass[component[core]].sum() / mass.sum())
    radial = np.sum(r[core] * proper[core], axis=1)
    dilation = np.dot(mass, radial) / (hubble * dx**2 * np.dot(mass, d2[core]))
    return dict(half_width_cells=radius, half_width_kpc=radius*dx,
                bulk_peculiar_kms=bulk.tolist(), frame_acceleration_km2_s2_kpc=gravity.tolist(),
                core_dilation_over_H=float(dilation),
                centre_kinetic_km2_s2=float(kinetic[centre]),
                centre_enthalpy_km2_s2=float(GAMMA*thermal[centre]),
                barrier_peculiar_km2_s2=peculiar_limit, barrier_proper_km2_s2=total_limit,
                centre_margin_km2_s2=float(margin[centre]),
                well_offsets_cells=offsets, core_mass_fraction=fraction,
                qualifies=centred and fraction >= .5)


def measure_patch(fields, meta):
    """Reduce the volume averages of conserved quantities after AMR restriction."""
    scale = meta["velocity_unit_kms"]
    density, momentum = fields[..., 0], fields[..., 1:4]
    velocity = momentum / density[..., None]
    kinetic = fields[..., 5] / density
    dispersion = 2 * kinetic - np.sum(velocity**2, axis=-1)
    if (dispersion < -1.e-12 * np.maximum(2*kinetic, 1.e-30)).any():
        raise ValueError("Negative subcell velocity variance")
    return assess(density, velocity*scale, fields[..., 4]/density*scale**2,
                  dispersion.clip(min=0)*scale**2, fields[..., 6]*scale**2,
                  fields[..., 7:10]*scale**2/meta["box_kpc"], meta["box_kpc"]/N,
                  meta["H_kms_kpc"], meta["background_inward_m_s2_kpc"] * M_PER_KPC / 1.e6)


def catalogue(fields, origin, trace, meta):
    covered = fields[..., 10] == 1
    density = fields[..., 0] * (meta["omega_m"]/meta["omega_b"])
    maxima, counts = peaks(density, trace, covered)
    entries = []
    for site in maxima:
        row = dict(cell_xyz=(site+origin).tolist(), density_over_mean=float(density[tuple(site)]),
                   radii=[], status="insufficient_coverage")
        for radius in RADII:
            where = crop(site, radius)
            if covered[where].shape != (2*radius+1,)*3 or not covered[where].all():
                break
            row["radii"].append(measure_patch(fields[where], meta))
        if len(row["radii"]) == len(RADII):
            row["status"] = ("candidate" if all(item["qualifies"] for item in row["radii"])
                             else "below_criterion")
        entries.append(row)
    for status in ("insufficient_coverage", "candidate", "below_criterion"):
        counts[status] = sum(row["status"] == status for row in entries)
    return dict(meta=meta, counts=counts, peaks=entries)


def candidates(catalog):
    return [item for item in catalog["peaks"] if item["status"] == "candidate"]


def links(first, second, *, simultaneous=False):
    """Match equal epochs or extrapolate both centres to a common conformal time."""
    h1, h2 = first["meta"], second["meta"]
    a, b = h1["aexp"], h2["aexp"]
    drift = 0.
    if simultaneous:
        if not np.isclose(a, b, rtol=1.e-11, atol=0):
            raise ValueError("Spatial comparison requires the same expansion factor")
    else:
        if h1["model"] != h2["model"] or b <= a:
            raise ValueError("Persistence requires one model at increasing epochs")
        params = ("h0", "omega_m", "omega_l", "omega_k")
        cosmo = [h1[key] for key in params]
        np.testing.assert_allclose(cosmo, [h2[key] for key in params], rtol=1.e-10, atol=1.e-12)
        np.testing.assert_allclose(h1["box_kpc"]/a, h2["box_kpc"]/b, rtol=1.e-10)
        integral, _ = quad(lambda u: 1/(u*u*expansion_rate_kms_per_kpc(u, *cosmo)), a, b)
        drift = .5 * integral * N / (h1["box_kpc"]/a)

    def positions(rows, direction):
        return np.array([np.array(row["cell_xyz"]) + .5
                         + direction*drift*np.array(row["radii"][0]["bulk_peculiar_kms"])
                         for row in rows], float).reshape(-1, 3) % N

    left, right = candidates(first), candidates(second)
    x, y = positions(left, 1), positions(right, -1)
    neighbours = cKDTree(x, boxsize=N).query_ball_tree(cKDTree(y, boxsize=N), MATCH)
    degree = np.bincount([j for js in neighbours for j in js], minlength=len(right))
    matches = []
    for i, js in enumerate(neighbours):
        if len(js) == 1 and degree[js[0]] == 1:
            j = js[0]
            delta = (x[i]-y[j]+N/2) % N - N/2
            matches.append(dict(first=left[i]["cell_xyz"], second=right[j]["cell_xyz"],
                                separation_cells=float(np.linalg.norm(delta))))
    return dict(first_candidates=len(left), second_candidates=len(right),
                total_edges=sum(map(len, neighbours)), unique_pairs=matches,
                half_drift_cells_per_kms=drift, spacing_within_limit=bool(simultaneous or b/a <= 1.3),
                eligible_for_persistence=bool(not simultaneous and b/a <= 1.3
                    and h1["synchronized"] and h2["synchronized"] and matches))
