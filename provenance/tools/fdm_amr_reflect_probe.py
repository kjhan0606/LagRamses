"""Compare connected and reflecting HJM wave boundaries on the same fixed mesh."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_fdm_clock import audit
from check_fdm_interface_flux import audit_flux
from fdm_amr_interface import N, compare_regions, fields, regions
from fdm_timestep_convergence import poisson_force


def snapshot(run, step, case):
    return fields(run / f"output_{step:05d}/data_{step:05d}.h5", case)


def report(root, reference, endpoint):
    prior = json.loads((reference / "controls.json").read_text())
    registered = prior["histories"]["hjm_sync64"]["parent_intervals"]
    reference_norms = prior["comparisons"]["full"]["synchronous_solver64"]["final_force"]
    old_initial, old_rho0, mask, old_start = snapshot(reference / "hjm_sync64", 1, "hjm_connected")
    old_final, old_rho1, old_mask, old_steps = snapshot(reference / "hjm_sync64", 2, "hjm_connected")
    wave_final, wave_density, wave_mask, wave_steps = snapshot(reference / "wave64", 2, "wave64")
    np.testing.assert_array_equal(old_mask, mask)
    np.testing.assert_array_equal(wave_mask, mask)
    np.testing.assert_allclose(list(wave_final.values()), list(old_final.values()), rtol=1.e-11, atol=0)
    if old_start != 0 or wave_steps != old_steps or old_steps != len(registered):
        raise ValueError("The archived wave and HJM histories do not match")
    masks = regions(mask)
    faces = sum(np.count_nonzero(mask & ~np.roll(mask, shift, axis=axis))
                for axis in range(3) for shift in (-1, 1))
    histories, forces = {}, {}
    for name in ("hjm_connected", "hjm_reflect"):
        run = root / name
        h0, rho0, mask0, start = snapshot(run, 1, name)
        h1, rho1, mask1, steps = snapshot(run, 2, name)
        if start != 0 or steps != old_steps:
            raise ValueError("Wrong initial or final step in the probe")
        np.testing.assert_allclose(list(h0.values()), list(old_initial.values()), rtol=1.e-11, atol=0)
        np.testing.assert_allclose(list(h1.values()), list(old_final.values()), rtol=1.e-11, atol=0)
        np.testing.assert_allclose(h1["aexp"], endpoint, rtol=1.e-11, atol=0)
        np.testing.assert_array_equal(mask0, mask)
        np.testing.assert_array_equal(mask1, mask)
        np.testing.assert_allclose(rho0, old_rho0, rtol=0, atol=3.e-12)
        if name == "hjm_connected":
            np.testing.assert_allclose(rho1, old_rho1, rtol=0, atol=3.e-12)

        lines = (run / "run.log").read_text().splitlines()
        clocks = audit(lines, 6, steps)
        levels = clocks["levels"]
        if (not clocks["matched"] or set(levels) != {6, 7}
                or levels[6]["representation"] != "hjm" or levels[7]["representation"] != "wave"
                or levels[7]["calls"] != steps):
            raise ValueError("Both HJM probes must use the full matched synchronous interval")
        clock_rows = [line.split("RAR_FDM_CLOCK_V1", 1)[1].split()
                      for line in lines if "RAR_FDM_CLOCK_V1" in line]
        dt = [float(row[9]) for row in clock_rows if int(row[1]) == 6]
        np.testing.assert_allclose(dt, registered, rtol=1.e-10, atol=1.e-13)

        mass0 = rho0.mean(axis=(1, 2, 3))
        mass1 = rho1.mean(axis=(1, 2, 3))
        patch_transfer = (rho1-rho0)[:, mask].sum(axis=1)/N**3
        exterior_transfer = (rho1-rho0)[:, ~mask].sum(axis=1)/N**3
        np.testing.assert_allclose(mass1, mass0, rtol=0, atol=1.e-12)
        ledgers = [line for line in lines if "RAR_FDM_FLUX_V1" in line]
        reflect = [line.split("RAR_FDM_REFLECT_DRIFT_V1", 1)[1].split()
                   for line in lines if "RAR_FDM_REFLECT_DRIFT_V1" in line]
        if name == "hjm_connected":
            if reflect:
                raise ValueError("Connected control unexpectedly recorded the reflecting boundary")
            flux = audit_flux(lines, steps, 7)
            np.testing.assert_array_equal([sum(r["face_counts"]) for r in flux], faces)
            solid_angle = np.array([r["unsigned_face_mass"] for r in flux])
            signed = np.array([r["signed_face_mass"] for r in flux])
            np.testing.assert_allclose(signed.sum(), patch_transfer[1], rtol=1.e-6, atol=1.e-14)
            stats = dict(signed_face_mass=signed.sum(axis=0).tolist(), unsigned_face_mass=solid_angle.sum(axis=0).tolist(),
                         maximum_cn_relative_residual=max(r["cn_relative_residual"] for r in flux))
        else:
            if ledgers or [tuple(map(int, row[:2])) for row in reflect] != [
                    (step, 7) for step in range(steps) for _ in (1, 2)]:
                raise ValueError("Wrong reflecting-closure diagnostic sequence")
            data = np.array([list(map(float, row[2:])) for row in reflect])
            np.testing.assert_allclose(data[:, 0], np.repeat(np.array(dt)/2, 2), rtol=1.e-13, atol=0)
            if not np.isfinite(data).all() or np.any(data[:, 1] > 1.e-12):
                raise ValueError("Reflecting CN did not converge")
            if np.any(abs(data[:, 2]) > data[:, 3] + 1.e-14):
                raise ValueError("Reflecting CN changed fine mass beyond its residual and roundoff")
            np.testing.assert_allclose(patch_transfer[1], 0, rtol=0, atol=1.e-12)
            stats = dict(signed_face_mass=[0.]*6, unsigned_face_mass=[0.]*6,
                         maximum_cn_relative_residual=float(data[:, 1].max()),
                         maximum_half_drift_fine_mass_change=float(abs(data[:, 2]).max()))
        histories[name] = dict(affected_faces_per_half_drift=int(faces),
                               initial_component_mass=mass0.tolist(),
                               final_component_mass=mass1.tolist(),
                               refined_component_mass_change=patch_transfer.tolist(),
                               uncovered_component_mass_change=exterior_transfer.tolist(), **stats)
        forces[name] = poisson_force(rho1.sum(axis=0), h1)
    forces["wave64"] = poisson_force(wave_density.sum(axis=0), wave_final)
    results = {}
    for left, right in (("hjm_connected", "wave64"), ("hjm_reflect", "wave64"),
                        ("hjm_reflect", "hjm_connected")):
        measured = compare_regions(forces[left], forces[right], masks)
        for region, values in measured.items():
            values["delta_over_finest_wave_final"] = values["delta_rms_code"]/reference_norms[region]["reference_rms_code"]
        results[f"{left}_minus_{right}"] = measured
    return dict(endpoint=endpoint, parent_steps=old_steps, histories=histories, final_forces=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("endpoint", type=float)
    args = parser.parse_args()
    print(json.dumps(report(args.root, args.reference, args.endpoint), indent=2, allow_nan=False))
