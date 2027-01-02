"""Compare fixed-source gravity in the full G451 parent volume."""
import argparse
import json
import os
from pathlib import Path
import sys

import numpy as np
from scipy.fft import set_workers

from g451_paired_force import newton
from g451_parent_ring_forces import RADII, parent_poisson_scale, project, site_geometry, solve_samples
from g451_ring_environment import AZIMUTHS, load_parent
from rar_zoom_source import extract


def newtonian_total(gas, cdm, scale, geometry):
    """Project the Newtonian force of the summed source at each frame."""
    rhs = gas + cdm
    rhs *= scale * len(gas)**3
    rhs -= rhs.mean()
    field, residual = newton(rhs)
    return {frame: project(field, *points) for frame, points in geometry.items()}, float(residual)


def force_rows(lcdm, qumond, total, native, spacing):
    """Keep density and frame changes separate in the signed ring medians."""
    rows = {}
    for frame in native:
        fields = dict(
            newtonian_gas_and_cdm=total[frame],
            newtonian_lcdm_gas=lcdm[frame]["newtonian"],
            qumond_lcdm_gas=lcdm[frame]["qumond"],
            newtonian_qumond_gas=qumond[frame]["newtonian"],
            qumond_qumond_gas=qumond[frame]["qumond"],
        )
        rings = []
        for i, row in enumerate(native[frame]):
            radius = row["radius_physical_kpc"]
            rings.append(dict(
                radius_proper_kpc=radius,
                parent_resolved=bool(radius >= 2*spacing),
                native_amr_resolved=bool(radius >= 2*row["cell_width_physical_min_median_max_kpc"][-1]
                                         and row["azimuths_in_center_leaf"] == 0),
                native_m_s2=row["inward_force_median_m_s2"],
                inward_median_m_s2={key: float(np.median(values[i])) for key, values in fields.items()},
                outward_azimuth_fraction={key: float(np.mean(values[i] < 0))
                                          for key, values in fields.items()},
            ))
        rows[frame] = rings
    return rows


def project_mesh(paths, state, geometry, level, base_level, gas_mass):
    """Solve once per source on the periodic mesh and project onto arbitrary rings."""
    n = 2**level
    print(f"Depositing gas and CDM in the {n}^3 Lambda CDM parent", file=sys.stderr, flush=True)
    gas, cdm, meta = extract(paths["l"], [.5, .5, .5], level, n)
    if meta["start"] != [0, 0, 0] or not meta["mass_msun"]["cdm"] > 0:
        raise ValueError("Expected the full periodic Lambda CDM source")
    if any(meta["mass_msun"][key] for key in ("stars", "black_holes")):
        raise ValueError("Expected the archived pre-stellar Lambda CDM checkpoint")
    np.testing.assert_allclose(meta["scale_factor"], state["l"]["aexp"], rtol=1.e-12, atol=0)
    scale = parent_poisson_scale(paths["l"])
    print(f"Solving the {n}^3 Lambda CDM source with and without CDM", file=sys.stderr, flush=True)
    total, residual_total = newtonian_total(gas, cdm, scale, geometry)
    del cdm
    lcdm, residual_l = solve_samples(gas, scale, geometry)
    del gas

    print(f"Depositing gas in the {n}^3 QUMOND parent", file=sys.stderr, flush=True)
    gas, actual_level, box = load_parent(paths["q"], state["q"], refinement=level-base_level)
    if actual_level != level:
        raise ValueError("The QUMOND parent level differs from the Lambda CDM mesh")
    np.testing.assert_allclose(meta["physical_box_kpc"], box, rtol=1.e-12, atol=0)
    np.testing.assert_allclose(gas.sum(), gas_mass, rtol=1.e-10, atol=0)
    # The code-unit factors change by cosmology but give the same physical Poisson source.
    scale_q = parent_poisson_scale(paths["q"])
    np.testing.assert_allclose(scale, scale_q, rtol=2.e-7, atol=0)
    print(f"Solving the {n}^3 QUMOND source in both frames", file=sys.stderr, flush=True)
    qumond, residual_q = solve_samples(gas, scale_q, geometry)
    del gas

    meta = dict(cells=n, cell_proper_kpc=box/n, lcdm_masses_msun=meta["mass_msun"],
                poisson_residuals=dict(lcdm_newtonian_total=residual_total, lcdm_gas=residual_l,
                                       qumond_gas=residual_q))
    return (lcdm, qumond, total), meta


def compare_mesh(paths, state, geometry, native, level, base_level, gas_mass):
    fields, meta = project_mesh(paths, state, geometry, level, base_level, gas_mass)
    meta["frames"] = force_rows(*fields, native, meta["cell_proper_kpc"])
    return meta


def compare(paths, report, measurements, cutout, old_qumond, prior_parent):
    state = report["models"]
    if (report["stage"], report["scope"], cutout["step"], old_qumond["step"], prior_parent["step"]) != (
            "step621", "pair", state["l"]["step"], state["q"]["step"], state["q"]["step"]):
        raise ValueError("Expected the same verified paired epoch used in the earlier calculations")
    centres = {m: cutout["models"][m]["peak_box"] for m in paths}
    return paired_fields(paths, state, measurements, centres, old_qumond["parent_level"],
                         old_qumond["parent_box_proper_kpc"], old_qumond["parent_gas_mass_msun"],
                         prior_parent)


def paired_fields(paths, state, measurements, centres, base_level, box, gas_mass, prior_parent):
    """Apply both force laws to both gas fields in each of two independently measured frames."""
    if any(m["active_stars"] for m in state.values()):
        raise ValueError("Expected gas before stellar birth")
    np.testing.assert_allclose(state["l"]["aexp"], state["q"]["aexp"], rtol=1.e-12, atol=0)
    frames, geometry, native = {}, {}, {}
    for model, path in paths.items():
        history = measurements["centre_rings"][model]
        frame = history["profiles"][history["selections"]["tag"]]
        np.testing.assert_array_equal(frame["xyz_box"], centres[model])
        refs = {model: dict(centre_box=centres[model])}
        sample, native_at_frame = site_geometry(path, box, {model: frame}, refs)
        geometry.update(sample)
        native.update(native_at_frame)
        frames[model] = frame["xyz_box"]

    meshes = {}
    for offset in (0, 1):
        level = base_level + offset
        n = str(2**level)
        result = compare_mesh(paths, state, geometry, native, level, base_level, gas_mass)
        older = prior_parent["meshes"][n]["sites"]["tag"]["rings"]
        earlier = [r["inward_median_m_s2"]["full_qumond"] for r in older]
        replay = [r["inward_median_m_s2"]["qumond_qumond_gas"] for r in result["frames"]["q"]]
        np.testing.assert_allclose(replay, earlier, rtol=1.e-10, atol=1.e-24)
        meshes[n] = result

    for key, mass in meshes[str(2**base_level)]["lcdm_masses_msun"].items():
        np.testing.assert_allclose(mass, meshes[str(2**(base_level+1))]["lcdm_masses_msun"][key],
                                   rtol=1.e-10, atol=0)
    offset = np.asarray(frames["l"]) - frames["q"]
    separation = float(np.linalg.norm((offset+.5) % 1-.5)*box)
    return dict(step=state["q"]["step"], redshift=1/state["q"]["aexp"]-1, active_stars=0,
                parent_box_proper_kpc=box, azimuths=AZIMUTHS, peak_separation_proper_kpc=separation,
                peak_positions_box=frames,
                scope=("Instantaneous signed radial accelerations on the full periodic volume before stellar "
                       "birth. The same two gas distributions are sampled in both archived stellar-free "
                       "frames. The Newtonian total includes only the Lambda CDM gas and CDM."),
                meshes=meshes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("lcdm", "qumond", "report", "measurements", "cutout", "old_qumond", "prior_parent"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    with set_workers(int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))):
        result = compare(dict(l=args.lcdm, q=args.qumond), *(json.loads(path.read_text()) for path in
                         (args.report, args.measurements, args.cutout, args.old_qumond, args.prior_parent)))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
