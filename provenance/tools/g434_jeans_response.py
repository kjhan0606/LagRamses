"""Conditional Jeans-length sensitivity to the local uniform-field QUMOND kernel."""

import numpy as np

from g434_jeans_snapshot import G_SI, REGIONS
from ramses_snapshot_units import M_PER_KPC, MSUN_G, physical_units


def response(y):
    """Eigenvalues of the linearized simple-nu flux along and across the field."""
    root = np.sqrt(.25 + 1/y)
    return .5 + .5*root + .125/root, .5 + root


class JeansResponse:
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

    def add(self, level, region, rho, energy, newtonian_force):
        y = np.linalg.norm(newtonian_force, axis=0)/self.a0_code
        if not np.isfinite(y).all() or np.any(y < 0):
            raise ValueError("Invalid registered Newtonian acceleration magnitude")
        resolved = y > 0
        jeans = 2.**level*self.jeans_factor*np.sqrt(energy/rho)
        parallel, transverse = response(np.where(resolved, y, 1.))
        weights = rho*8.**(-level)
        masks = (jeans < 4, resolved & (jeans < 4*np.sqrt(parallel)),
                 resolved & (jeans < 4*np.sqrt(transverse)))
        for i, name in enumerate(REGIONS):
            selected = region == i
            sums = self.sums.setdefault(name, {}).setdefault(level, np.zeros((5, 2)))
            subsets = (selected, selected & ~resolved, *(selected & mask for mask in masks))
            for index, mask in enumerate(subsets):
                sums[index] += [mask.sum(), weights[mask].sum()]

    def report(self):
        names = ("all", "zero_newtonian_field", "gas_newtonian_below_four",
                 "qumond_parallel_below_four", "qumond_transverse_below_four")
        return dict(
            a0_code=float(self.a0_code), unit_source=self.unit_source,
            by_region_level={
                name: {str(level): {key: dict(leaves=int(row[0]), gas_mass=float(row[1]))
                                    for key, row in zip(names, sums, strict=True)}
                       for level, sums in levels.items()}
                for name, levels in self.sums.items()
            },
        )
