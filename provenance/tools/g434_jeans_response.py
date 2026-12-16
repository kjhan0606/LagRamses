"""Conditional Jeans-length sensitivity to the local uniform-field QUMOND kernel."""

import numpy as np

from g434_jeans_snapshot import G_SI, REGIONS
from ramses_snapshot_units import M_PER_KPC, MSUN_G, physical_units


def response(y):
    """Eigenvalues of the linearized simple-nu flux along and across the field."""
    root = np.sqrt(.25 + 1/y)
    return .5 + .5*root + .125/root, .5 + root


def sibling_force_change(force, parents, children, octs):
    """Maximum vector change across the three face-sharing sibling directions."""
    siblings = np.full((3, octs, 8), np.nan)
    siblings[:, parents, children] = force
    neighbours = siblings[:, parents[:, None], children[:, None] ^ np.array([1, 2, 4])]
    valid = np.isfinite(neighbours).all(axis=(0, 2))
    change = np.max(np.linalg.norm(neighbours - force[:, :, None], axis=0), axis=1)
    return change, valid


class JeansResponse:
    COUNTS = (
        "all", "zero_newtonian_field", "gas_newtonian_below_four",
        "qumond_parallel_below_four", "qumond_transverse_below_four",
        "qumond_parallel_below_two", "qumond_transverse_below_two",
        "qumond_parallel_below_one", "qumond_transverse_below_one",
        "three_same_level_siblings", "sibling_force_change_above_tenth",
        "sibling_force_change_above_local_force",
    )

    def __init__(self, path, header):
        a, box, h0, om, gamma = (
            float(header[key].item()) for key in ("aexp", "boxlen_ini", "h0", "omega_m", "gamma")
        )
        a0, *external = header["qumond_accelerations"]
        if np.any(external) or header["qumond_mu_type"].item() != 1 or a0 <= 0:
            raise ValueError("Expected simple nu, positive a0, and zero imposed external field")
        units = physical_units(path, a, box, h0, om)
        length = units.box_kpc*M_PER_KPC
        self.a0_code = a0*.01*units.time_seconds**2/length
        density_unit = units.mass_msun*(MSUN_G/1000)/length**3
        self.jeans_factor = np.sqrt(np.pi*gamma*(gamma-1)/(G_SI*density_unit))/units.time_seconds
        self.sums = {}
        self.unit_source = units.source

    def add(self, level, region, rho, energy, newtonian_force, parents, children, octs):
        strength = np.linalg.norm(newtonian_force, axis=0)
        y = strength/self.a0_code
        if not np.isfinite(y).all() or np.any(y < 0):
            raise ValueError("Invalid registered Newtonian acceleration magnitude")
        resolved = y > 0
        jeans = 2.**level*self.jeans_factor*np.sqrt(energy/rho)
        parallel, transverse = response(np.where(resolved, y, 1.))
        weights = rho*8.**(-level)
        parallel_scale = jeans/np.sqrt(parallel)
        transverse_scale = jeans/np.sqrt(transverse)
        change, siblings = sibling_force_change(newtonian_force, parents, children, octs)
        measured = siblings & resolved
        masks = [jeans < 4]
        for samples in (4, 2, 1):
            masks.extend((resolved & (parallel_scale < samples), resolved & (transverse_scale < samples)))
        masks.extend((measured, measured & (change > .1*strength), measured & (change > strength)))
        for i, name in enumerate(REGIONS):
            selected = region == i
            sums = self.sums.setdefault(name, {}).setdefault(level, np.zeros((len(self.COUNTS), 2)))
            subsets = (selected, selected & ~resolved, *(selected & mask for mask in masks))
            for index, mask in enumerate(subsets):
                sums[index] += [mask.sum(), weights[mask].sum()]

    def report(self):
        return dict(
            a0_code=float(self.a0_code), unit_source=self.unit_source,
            by_region_level={
                name: {str(level): {key: dict(leaves=int(row[0]), gas_mass=float(row[1]))
                                    for key, row in zip(self.COUNTS, sums, strict=True)}
                       for level, sums in levels.items()}
                for name, levels in self.sums.items()
            },
        )
