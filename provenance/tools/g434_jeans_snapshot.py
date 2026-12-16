"""Measure early gas density and the gas-only Newtonian Jeans resolution proxy."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from g434_matched_thermal import CHUNK, LEVEL, refmap
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, MSUN_G, physical_units

G_SI = 6.6740800e-11
X_H = 0.76
M_H_KG = 1.6605390e-27
REGIONS = ("unmarked", "initial_zoom_mask")
JEANS_CUTS = (4, 8, 16)


def measure(snapshot, mask, *, ledger=None):
    counts = np.zeros(2, dtype=np.int64)
    volume = np.zeros(2, dtype=np.int64)
    profiles = {region: {} for region in REGIONS}
    gas_mass = {region: {} for region in REGIONS}
    with h5py.File(snapshot, "r") as f:
        header = f["header"].attrs
        a, box, h0, om, ob, gamma = (
            header[key].item() for key in ("aexp", "boxlen_ini", "h0", "omega_m", "omega_b", "gamma")
        )
        first, last, boundary = (header[key].item() for key in ("levelmin", "nlevelmax", "nboundary"))
        if first != LEVEL or boundary != 0 or header["boxlen"].item() != 1.0 or not 0 < ob <= om * (1 + 1e-6):
            raise ValueError("Unexpected Group 434 mesh or baryon fraction")
        if not np.isclose(gamma, 5 / 3, rtol=1e-14) or any(
            key in header for key in ("mhd_ct_layout", "cosmic_ray_values", "dust_energy_field_index")
        ):
            raise ValueError("Expected nonrelativistic ideal gas without additional energy fields")
        units = physical_units(snapshot, a, box, h0, om)
        if ledger is not None:
            ledger.setup(f)
        length = units.box_kpc * M_PER_KPC
        scale_d = units.mass_msun * (MSUN_G / 1000) / length**3
        scale_v = length / units.time_seconds
        for level in range(first, last + 1):
            name = f"level_{level}"
            if name not in f["amr"]:
                continue
            amr, gas = f["amr"][name], f["hydro"][name]
            grids = len(amr["xg_1"])
            dx = length * 2.0**(-level)
            for start in range(0, grids, CHUNK):
                stop = min(start + CHUNK, grids)
                slab = slice(8 * start, 8 * stop)
                flags = amr["son_flag"][slab].reshape(-1, 8)
                if not np.isin(flags, (0, 1)).all():
                    raise ValueError("Invalid AMR child flags")
                parents, children = np.nonzero(flags == 0)
                if not parents.size:
                    continue
                coordinates = np.column_stack([amr[f"xg_{i}"][start:stop] for i in (1, 2, 3)])
                cells = 2 * grid_parent_coordinates(coordinates, level)[parents] + CHILD_BITS[children]
                regions = mask[tuple((cells >> (level - LEVEL)).T)]
                count = np.bincount(regions, minlength=2)
                counts += count
                volume += count * 8 ** (last - level)
                state = np.array([gas[f"uold_{i}"][slab].reshape(-1, 8)[parents, children] for i in range(1, 6)])
                rho = state[0]
                if not np.isfinite(state).all() or np.any(rho <= 0):
                    raise ValueError("Invalid gas state")
                energy = state[4] / rho - 0.5 * np.sum((state[1:4] / rho)**2, axis=0)
                if np.any(energy <= 0):
                    raise ValueError("Nonpositive specific internal energy")
                density = rho * scale_d
                n_h = X_H * density / (1e6 * M_H_KG)
                sound_speed_squared = gamma * (gamma - 1) * energy * scale_v**2
                jeans_cells = np.sqrt(np.pi * sound_speed_squared / (G_SI * density)) / dx
                if ledger is not None:
                    ledger.add(level, start + parents, regions, rho, jeans_cells, n_h)
                for i, region in enumerate(REGIONS):
                    if not count[i]:
                        continue
                    indices = np.flatnonzero(regions == i)
                    dense = indices[np.argmax(n_h[indices])]
                    profile = profiles[region].setdefault(level, dict(
                        cell_width_pc=1000 * dx / M_PER_KPC, leaves=0, below_four_jeans_cells=0,
                        above_one_h_per_cm3=0, minimum_jeans_cells=None, densest_leaf=None,
                    ))
                    profile["leaves"] += int(count[i])
                    selected_density = rho[indices]
                    selected_jeans = jeans_cells[indices]
                    cell_mass = units.mass_msun * 8.0**(-level)
                    mass = gas_mass[region].setdefault(level, np.zeros(2 + len(JEANS_CUTS)))
                    mass[0] += selected_density.sum() * cell_mass
                    mass[1] += selected_density[n_h[indices] >= 1].sum() * cell_mass
                    profile.setdefault("leaves_below_jeans_samples", dict.fromkeys(JEANS_CUTS, 0))
                    for j, cut in enumerate(JEANS_CUTS):
                        under = selected_jeans < cut
                        profile["leaves_below_jeans_samples"][cut] += int(under.sum())
                        mass[2 + j] += selected_density[under].sum() * cell_mass
                    profile["below_four_jeans_cells"] += int(np.count_nonzero(jeans_cells[indices] < 4))
                    profile["above_one_h_per_cm3"] += int(np.count_nonzero(n_h[indices] >= 1))
                    minimum = float(np.min(jeans_cells[indices]))
                    old_minimum = profile["minimum_jeans_cells"]
                    profile["minimum_jeans_cells"] = minimum if old_minimum is None else min(minimum, old_minimum)
                    if profile["densest_leaf"] is None or n_h[dense] > profile["densest_leaf"]["hydrogen_per_cm3"]:
                        profile["densest_leaf"] = dict(
                            level=level,
                            center_box_fraction=((cells[dense] + 0.5) * 2.0**(-level)).tolist(),
                            hydrogen_per_cm3=float(n_h[dense]),
                            density_to_mean_baryons=float(rho[dense] * om / ob),
                            newtonian_gas_jeans_cells=float(jeans_cells[dense]),
                        )
    np.testing.assert_array_equal(volume, np.bincount(mask.ravel(), minlength=2) * 8 ** (last - LEVEL))
    sampling = {}
    for region, levels in profiles.items():
        if not levels:
            continue
        mass = sum(gas_mass[region].values())
        level_volumes = {level: 8.0**(-level) for level in levels}
        total_volume = sum(profile["leaves"] * level_volumes[level] for level, profile in levels.items())
        sampling[region] = dict(
            total_gas_mass_msun=float(mass[0]),
            gas_mass_at_n_h_ge_one_msun=float(mass[1]),
            below_jeans_samples={
                cut: dict(
                    volume_fraction=sum(
                        profile["leaves_below_jeans_samples"][cut] * level_volumes[level]
                        for level, profile in levels.items()
                    ) / total_volume,
                    gas_mass_fraction=float(mass[2 + j] / mass[0]),
                )
                for j, cut in enumerate(JEANS_CUTS)
            },
        )
    return dict(
        resolution_sampling=sampling,
        scale_factor=a, physical_box_kpc=units.box_kpc, unit_source=units.source,
        total_leaves=counts.tolist(), regions=profiles,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("lcdm_mask", "qumond_mask", "lcdm", "qumond", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    lhs, reg_lhs = refmap(args.lcdm_mask)
    rhs, reg_rhs = refmap(args.qumond_mask)
    np.testing.assert_array_equal(lhs, rhs)
    np.testing.assert_allclose(reg_lhs, reg_rhs, rtol=0, atol=0)
    results = {"lcdm": measure(args.lcdm, lhs), "qumond": measure(args.qumond, rhs)}
    np.testing.assert_allclose(results["lcdm"]["scale_factor"], results["qumond"]["scale_factor"], rtol=1e-11, atol=0)
    np.testing.assert_allclose(
        results["lcdm"]["physical_box_kpc"], results["qumond"]["physical_box_kpc"], rtol=1e-9, atol=0
    )
    with args.output.open("x") as output:
        json.dump(results, output, indent=2, allow_nan=False)
        output.write("\n")


if __name__ == "__main__":
    main()
