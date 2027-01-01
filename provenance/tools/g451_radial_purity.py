"""Independent particle census in proper spheres centred on the G451 RAR frame."""

import math
from pathlib import Path

import h5py
import numpy as np

from ramses_snapshot_units import physical_units


BLOCK = 2**18


def _census(particles, centre, edges_squared, mass_classes):
    """Bin once per particle. A particle on a sphere belongs to that aperture."""
    n = particles.attrs["npart_total"].item()
    fields = ("ptypep", "mass", "x_1", "x_2", "x_3")
    if any(particles[k].shape != (n,) for k in fields):
        raise ValueError("Invalid particle array length")
    bins = len(edges_squared) + 1  # Last bin holds the rest of the periodic box.
    counts = np.zeros((3, bins), dtype=np.int64)
    sums = np.zeros((2, bins))
    minimum = None
    boundaries = (mass_classes[1:] + mass_classes[:-1]) / 2
    for start in range(0, n, BLOCK):
        sl = slice(start, start + BLOCK)
        kind, mass = particles["ptypep"][sl], particles["mass"][sl]
        xyz = np.column_stack([particles[k][sl] for k in fields[2:]])
        if not np.all(np.isin(kind, (0, 1, 2)) & np.isfinite(mass) & (mass >= 0)):
            raise ValueError("Invalid particle species or mass")
        if not np.all((xyz >= 0) & (xyz <= 1)):
            raise ValueError("Invalid particle position")
        delta = (xyz - centre + .5) % 1. - .5
        radial_bin = np.searchsorted(edges_squared, np.einsum("ij,ij->i", delta, delta))
        counts[2] += np.bincount(radial_bin[(kind == 1) & (mass > 0)], minlength=bins)
        dm = kind == 0
        if not dm.any():
            continue
        if not mass_classes.size:
            raise ValueError("Unexpected CDM in QUMOND checkpoint")
        weights = mass[dm]
        which = np.searchsorted(boundaries, weights)
        if not np.allclose(weights, mass_classes[which], rtol=1e-6, atol=0):
            raise ValueError("CDM mass inconsistent with the IC hierarchy")
        smallest = float(weights.min())
        minimum = smallest if minimum is None else min(minimum, smallest)
        indices = radial_bin[dm]
        for index, mask in enumerate((which == 0, which > 0)):
            counts[index] += np.bincount(indices[mask], minlength=bins)
            sums[index] += np.bincount(indices[mask], weights=weights[mask], minlength=bins)
    if mass_classes.size and not counts[0].any():
        raise ValueError("Missing finest CDM class in the entire checkpoint")
    return counts.cumsum(axis=1), sums.cumsum(axis=1), minimum


def particle_profile(path: Path, model: str, level: int, profile: dict) -> dict:
    """Check the paired_epoch census and report enclosed CDM mass fractions.

    Stellar counts include every positive-mass star in the sphere. Sink samples
    are excluded. The fraction is undefined where there is no enclosed CDM.
    """
    if model not in ("l", "q") or level not in (12, 13):
        raise ValueError("Expected a G451 model and IC level")
    row = profile["models"][model]
    stage = profile["stage"].split("-")[0]
    if stage in ("l12", "l13") and stage != f"l{level}":
        raise ValueError("Profile and IC level disagree")
    if Path(row["snapshot"]).resolve() != path.resolve():
        raise ValueError("Profile references a different checkpoint")
    if "selected" not in row:
        raise ValueError("Missing selected stellar centre")
    selected, group = row["selected"], row["group"]
    centre = np.asarray(selected["centre_box"], dtype=float)
    if (centre.shape != (3,) or not np.all((centre >= 0) & (centre <= 1))
            or not np.array_equal(centre, group["centre_box"])
            or selected["first_star_id"] != group["first_star_id"]):
        raise ValueError("Inconsistent stellar centre")
    radii = np.asarray(profile["proper_radii_kpc"], dtype=float)
    if (radii.ndim != 1 or not radii.size or not np.isfinite(radii).all()
            or radii[0] <= 0 or not np.all(np.diff(radii) > 0)):
        raise ValueError("Invalid profile radii")
    with h5py.File(path, "r") as snapshot:
        h = snapshot["header"].attrs
        a, width, h0, om, ob = (h[k].item() for k in ("aexp", "boxlen_ini", "h0", "omega_m", "omega_b"))
        if (not math.isclose(a, profile["aexp"], rel_tol=1e-11)
                or not all(math.isfinite(v) and v > 0 for v in (a, width, h0, om, ob))
                or h["boxlen"].item() != 1 or h["levelmin"].item() != 8
                or np.asarray(h.get("qumond_force_enabled", 0)).item() != int(model == "q")
                or (model == "q" and not math.isclose(om, ob, rel_tol=1e-6))
                or (model == "l" and om <= ob)):
            raise ValueError("Inconsistent checkpoint epoch, geometry or matter content")
        box = physical_units(path, a, width, h0, om).box_kpc
        if not 0 < radii[-1] / box < .5:
            raise ValueError("Aperture exceeds the periodic half box")
        # Anchor the CDM hierarchy to the requested initial level, independently
        # of the smallest mass observed in the aperture or even the whole box.
        classes = ((1. - ob / om) * np.exp2(-3. * np.arange(level, 7, -1))
                   if model == "l" else np.empty(0))
        counts, sums, minimum = _census(snapshot["particles"], centre, (radii / box)**2, classes)

    fine, coarse, stars = counts
    if stars[-1] != row["stars"] or fine[-1] + coarse[-1] != row["cdm_records"]:
        raise ValueError("Global particle counts disagree with the stellar profile")
    outer = row["particle_aperture"]
    if (outer["radius_proper_kpc"] != radii[-1] or outer["positive_mass_stars"] != stars[-2]
            or outer["dark_matter_particles"] != fine[-2] + coarse[-2]
            or outer["finest_mass_dark_matter_particles"] != fine[-2]
            or outer["finest_dark_matter_particle_mass_code"] != minimum):
        raise ValueError("Outer aperture disagrees with the stellar profile")
    total = sums.sum(axis=0)
    apertures = [dict(radius_kpc=float(radius), fine_cdm_count=int(fine[i]),
                      coarse_cdm_count=int(coarse[i]), stellar_count=int(stars[i]),
                      coarse_cdm_fraction=float(sums[1, i] / total[i]) if total[i] else None)
                 for i, radius in enumerate(radii)]
    return dict(model=model, level=level, centre_box=centre.tolist(), box_kpc=float(box),
                apertures=apertures)
