"""Measure longitudinal and transverse gas velocity on the common Group 434 parent mesh."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.fft import rfftn

from g434_initial_velocity import velocity
from g434_matched_density import grafic_density
from g434_matched_thermal import CHUNK, LEVEL, N, refmap
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from lcdm_g434_mode_pairs import BOX, EDGES, metrics, parent_modes
from ramses_snapshot_units import M_PER_KPC, physical_units


def snapshot_gas_moments(path, *, include_forces=False):
    """Project mass, momentum and optional thermal and gravity terms."""
    totals = np.zeros((8 if include_forces else 4, N**3))
    coverage = np.zeros(N**3, dtype=np.int64)
    with h5py.File(path, "r") as snapshot:
        attrs = snapshot["header"].attrs
        a, om, ob, box, h0 = (float(attrs[name].item()) for name in
                             ("aexp", "omega_m", "omega_b", "boxlen_ini", "h0"))
        first, last, boundary = (int(attrs[name].item()) for name in
                                 ("levelmin", "nlevelmax", "nboundary"))
        if (first != LEVEL or boundary != 0 or not LEVEL <= last <= 13
                or attrs["boxlen"].item() != 1 or not 0 < ob <= om*(1.+1.e-6)):
            raise ValueError("Expected a periodic Group 434 gas hierarchy")
        units = physical_units(path, a, box, h0, om)
        if include_forces:
            gamma = float(attrs["gamma"].item())
            if (not np.isclose(gamma, 5/3, rtol=1.e-14)
                    or {"mhd_ct_layout", "cosmic_ray_values", "dust_energy_field_index"}.intersection(attrs)):
                raise ValueError("Expected single-fluid ideal-gas thermal variables")
        for lev in range(first, last+1):
            label = f"level_{lev}"
            if label not in snapshot["amr"]:
                continue
            amr = snapshot["amr"][label]
            hydro = snapshot["hydro"][label]
            count = len(amr["xg_1"])
            state = [hydro[f"uold_{field}"] for field in range(1, 5)]
            flags = amr["son_flag"]
            if include_forces:
                gravity = snapshot["gravity"][label]
                state.extend([hydro["uold_5"], *(gravity[f"f_{i}"] for i in range(1, 4))])
            if any(array.shape != (8*count,) for array in [flags, *state]):
                raise ValueError(f"Invalid leaf arrays at level {lev}")
            for start in range(0, count, CHUNK):
                end = min(start+CHUNK, count)
                slab = slice(8*start, 8*end)
                son = flags[slab].reshape(-1, 8)
                if not np.isin(son, (0, 1)).all():
                    raise ValueError("Invalid native child flags")
                grid, child = np.nonzero(son == 0)
                coords = np.column_stack([amr[f"xg_{axis}"][start:end] for axis in (1, 2, 3)])
                parent = grid_parent_coordinates(coords, lev)
                coarse = (2*parent[grid]+CHILD_BITS[child]) >> (lev-LEVEL)
                index = np.ravel_multi_index(coarse.T, (N,)*3)
                values = np.array([field[slab].reshape(-1, 8)[grid, child] for field in state])
                if not np.isfinite(values).all() or np.any(values[0] <= 0):
                    raise ValueError("Invalid gas density or momentum")
                if include_forces:
                    rho = values[0]
                    values[4] = (gamma-1)*(values[4]-.5*np.sum(values[1:4]**2, axis=0)/rho)
                    if np.any(values[4] <= 0):
                        raise ValueError("Nonpositive thermal pressure")
                    values[5:] *= rho
                np.add.at(coverage, index, 8**(last-lev))
                for total, value in zip(totals, values, strict=True):
                    np.add.at(total, index, value*(8.**(-lev)))
    if not np.all(coverage == 8**(last-LEVEL)):
        raise ValueError("Incomplete leaf coverage on the parent mesh")
    np.testing.assert_allclose(totals[0].sum(), ob/om, rtol=3.e-6, atol=0)
    scale = units.box_kpc*M_PER_KPC/units.time_seconds/1000.
    totals[1:4] *= scale
    header = dict(aexp=a, omega_m=om, omega_b=ob, h0=h0, box_mpc_h=box)
    if include_forces:
        totals[4] *= scale**2
        totals[5:] *= scale/units.time_seconds
        header.update(physical_box_kpc=units.box_kpc, unit_source=units.source)
    return totals.reshape(-1, N, N, N), header


def snapshot_velocity(path):
    moments, header = snapshot_gas_moments(path)
    return moments[1:]/moments[0], header


def project(fields, select, radius, waves):
    # parent_modes returns waves in GRAFIC z-y-x axis order. The
    # snapshot and transposed GRAFIC fields here are x-y-z.
    direction = np.array(waves[::-1])/(radius*2*np.pi/BOX)
    transforms = np.array([rfftn(np.asarray(field, dtype=np.float64), workers=1)[select]/N**3
                           for field in fields])
    longitudinal = np.sum(direction*transforms, axis=0)
    transverse = transforms-direction*longitudinal
    np.testing.assert_allclose(np.sum(abs(transforms)**2, axis=0),
                               abs(longitudinal)**2+np.sum(abs(transverse)**2, axis=0),
                               rtol=2.e-13, atol=1.e-28)
    return longitudinal, transverse


def report(lcdm_ic, qumond_ic, lcdm_snapshot, qumond_snapshot, expected_aexp):
    select, weights, radius, _, waves = parent_modes()
    initial = []
    endpoint = []
    registrations = []
    box_sizes = []
    for root, snap in zip((lcdm_ic, qumond_ic), (lcdm_snapshot, qumond_snapshot), strict=True):
        _, registration = refmap(root / "ic_refmap")
        registrations.append(registration)
        _, initial_header = grafic_density(root / "ic_deltab")
        fields = (velocity(root / f"ic_velb{axis}", registration, initial_header) for axis in "xyz")
        initial.append(project(fields, select, radius, waves))
        evolved, header = snapshot_velocity(snap)
        for name in ("omega_m", "omega_b", "h0"):
            np.testing.assert_allclose(initial_header[name], header[name], rtol=2.e-6, atol=0)
        np.testing.assert_allclose(header["aexp"], expected_aexp, rtol=1.e-10, atol=0)
        input_box = initial_header["cell_mpc"]*N*initial_header["h0"]/100.
        np.testing.assert_allclose(header["box_mpc_h"], input_box, rtol=2.e-6, atol=0)
        box_sizes.append(header["box_mpc_h"])
        endpoint.append(project(evolved, select, radius, waves))
    np.testing.assert_array_equal(*registrations)
    np.testing.assert_allclose(*box_sizes, rtol=1.e-10, atol=0)
    pairs = dict(initial_qumond_over_lcdm=(initial[1], initial[0]),
                 endpoint_qumond_over_lcdm=(endpoint[1], endpoint[0]),
                 lcdm_endpoint_over_parent_ic=(endpoint[0], initial[0]),
                 qumond_endpoint_over_parent_ic=(endpoint[1], initial[1]))
    shells = []
    for low, high in zip(EDGES[:-1], EDGES[1:]):
        use = (radius >= low) & (radius < high)
        row = dict(mode_radius=[int(low), int(high)], full_modes=int(weights[use].sum()))
        for label, (measured, reference) in pairs.items():
            row[label] = dict(
                longitudinal=metrics(measured[0][use], reference[0][use], weights[use]),
                transverse_fraction_measured=fraction_transverse(measured, weights, use),
                transverse_fraction_reference=fraction_transverse(reference, weights, use))
        shells.append(row)
    return dict(grid=N, aexp=expected_aexp, box_mpc_h=box_sizes[0], shells=shells)


def fraction_transverse(fields, weights, use):
    longitudinal, transverse = fields
    transverse_power = np.sum(weights[use]*abs(transverse[:, use])**2)
    longitudinal_power = np.sum(weights[use]*abs(longitudinal[use])**2)
    return float(transverse_power/(longitudinal_power+transverse_power))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("lcdm_ic", "qumond_ic", "lcdm_snapshot", "qumond_snapshot", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--expected-aexp", required=True, type=float)
    args = parser.parse_args()
    result = report(args.lcdm_ic, args.qumond_ic, args.lcdm_snapshot,
                    args.qumond_snapshot, args.expected_aexp)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
