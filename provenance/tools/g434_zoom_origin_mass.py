"""Recover the initial finest-level gas mass and tighten the tracer origin bounds."""

import argparse
from contextlib import ExitStack
import json
from pathlib import Path
import struct

import h5py
import numpy as np

from g434_matched_thermal import CHUNK
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from lcdm_g434_music_replay import open_field, read_plane

FINE = 12


def initial_mass(root, checkpoint):
    density_path = root/f"level_{FINE:03d}"/"ic_deltab"
    mask_path = density_path.with_name("ic_refmap")
    with ExitStack() as stack:
        density, header, dims = open_field(stack, density_path)
        mask, mask_header, _ = open_field(stack, mask_path)
        if header != mask_header:
            raise ValueError("Finest density and mask registrations differ")
        nx, ny, nz = dims
        dx, x, y, z, a, matter, _, _, baryon = struct.unpack("<3i9f", header)[3:]
        for level in range(8, FINE):
            with ExitStack() as lower:
                _, coarse, _ = open_field(lower, root/f"level_{level:03d}"/"ic_deltab")
                # At an identical input scale factor the GRAFIC reader uses dfact=1.
                if coarse[28:] != header[28:]:
                    raise ValueError(f"Initial cosmology or epoch differs on level {level}")
        origin = np.array([x,y,z])/dx
        offset = np.rint(origin).astype(int)
        np.testing.assert_allclose(offset, origin, rtol=0., atol=.001)
        if not np.isclose(a, .01, rtol=1.e-7) or not np.isclose(baryon/matter, 1., rtol=1.e-8):
            raise ValueError("Unexpected initial baryon-only normalization")
        marked = np.empty((nz, ny, nx), dtype=bool)
        total_density = 0.
        count = 0
        for plane in marked:
            values = read_plane(mask, nx*ny, mask_path)
            if not np.isin(values, (0, 1)).all():
                raise ValueError("Initial L12 coverage is not binary")
            selected = values == 1
            plane[:] = selected.reshape(ny, nx)
            rho = 1.+read_plane(density, nx*ny, density_path)[selected].astype(np.float64)
            if np.any(rho < .1):
                raise ValueError("Initial density would activate the native floor")
            total_density += rho.sum()
            count += len(rho)

    # The checkpoint is linked to the initial geometry by the verified
    # no-regrid history. Verify its finest leaf locations against the input.
    with h5py.File(checkpoint, "r") as snap:
        actual = snap["header"].attrs
        if int(actual["nstep_coarse"].item()) != 8:
            raise ValueError("Expected the checked step-eight hierarchy")
        actual_baryon_fraction = float(actual["omega_b"].item()/actual["omega_m"].item())
        np.testing.assert_allclose(actual_baryon_fraction, baryon/matter, rtol=1.e-6)
        amr = snap[f"amr/level_{FINE}"]
        n = len(amr["xg_1"])
        if count != 8*n:
            raise ValueError("Active input cells differ from the native finest count")
        for start in range(0, n, CHUNK):
            stop = min(start+CHUNK, n)
            if np.any(amr["son_flag"][8*start:8*stop] != 0):
                raise ValueError("The reference finest level has refined children")
            centers = np.column_stack([amr[f"xg_{axis}"][start:stop] for axis in (1,2,3)])
            parents = grid_parent_coordinates(centers, FINE)
            cells = (2*parents[:,None,:]+CHILD_BITS[None,:,:]).reshape(-1,3)-offset
            if np.any(cells < 0) or np.any(cells >= dims):
                raise ValueError("Finest cell outside the GRAFIC rectangle")
            keys = np.ravel_multi_index(tuple(cells[:,::-1].T), marked.shape)
            if np.unique(keys).size != keys.size or not marked.ravel()[keys].all():
                raise ValueError("Native finest coordinates differ from the GRAFIC mask")
            marked.ravel()[keys] = False
    if np.any(marked):
        raise ValueError("Unmatched marked finest cells")
    return dict(scale_factor=a, code_mass=float(total_density*actual_baryon_fraction*8.**(-FINE)), leaves=count)


def tightened(rows, mass):
    results = []
    for row in rows:
        totals = np.zeros((2, 2, 2))
        for level, regions in row["by_level"].items():
            for i, region in enumerate(("outside_initial_mask", "inside_initial_mask")):
                item = regions[region]
                totals[i, int(int(level) >= FINE)] += [item["level12_origin_min"], item["level12_origin_max"]]
        low_global, high_global = totals.sum(axis=(0,1))
        lower_relaxation = max(0., low_global-mass)
        upper_relaxation = max(0., mass-high_global)
        excess = lower_relaxation+upper_relaxation
        report = {}
        for name, sums in (("outside_initial_mask",totals.sum(axis=1)),
                           ("at_level12_or_finer",totals.sum(axis=0)[::-1])):
            selected, remainder = sums
            # Allocate the minimum global correction either wholly to the
            # selected gas or wholly to its complement for each extremum.
            low = max(0., selected[0]-lower_relaxation, mass-remainder[1]-upper_relaxation)
            high = min(mass, selected[1]+upper_relaxation, mass-remainder[0]+lower_relaxation)
            if low > high and not np.isclose(low, high, rtol=0., atol=32*np.spacing(mass)):
                raise ValueError("Minimum-relaxation interval remains inconsistent")
            report[name] = sorted([low/mass, high/mass])
        results.append(dict(coarse_step=row["coarse_step"], scale_factor=row["scale_factor"],
                            tag_allowed_global_mass=[float(low_global), float(high_global)],
                            incompatibility_mass=float(excess),
                            incompatibility_over_initial_mass=float(excess/mass),
                            fractions=None if excess else report,
                            conditional_fractions_at_minimum_relaxation=report if excess else None))
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("initial_fields", "reference_snapshot", "tag_budget"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    initial = initial_mass(args.initial_fields, args.reference_snapshot)
    rows = json.loads(args.tag_budget.read_text())
    print(json.dumps(dict(initial=initial, epochs=tightened(rows, initial["code_mass"])),
                     indent=2, allow_nan=False))
