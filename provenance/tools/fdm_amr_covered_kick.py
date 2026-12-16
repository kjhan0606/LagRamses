"""Measure the potential kick on the covered base state and its force impact."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_fdm_clock import audit
from fdm_amr_interface import compare_regions, fields, regions
from fdm_timestep_convergence import poisson_force


def snap(run, index, label):
    return fields(run / f"output_{index:05d}/data_{index:05d}.h5", label)


def measure(root, archive, uniform, endpoint):
    prior = json.loads((archive / "controls.json").read_text())
    expected = prior["histories"]["wave64"]["parent_intervals"]
    h0, rho0, mask, start = snap(archive / "wave64", 1, "wave64")
    h1, old_final, m1, steps = snap(archive / "wave64", 2, "wave64")
    u1, u_density, _, ref_steps = snap(uniform / "uniform", 2, "uniform")
    np.testing.assert_array_equal(mask, m1)
    np.testing.assert_allclose(list(h1.values()), list(u1.values()), rtol=1.e-11, atol=0)
    np.testing.assert_allclose(h1["aexp"], endpoint, rtol=1.e-11, atol=0)
    if start != 0 or steps != len(expected) or ref_steps != steps:
        raise ValueError("Wrong registered initial or ending step")

    force = {"uniform": poisson_force(u_density.sum(axis=0), u1)}
    logs, fft, masses = {}, {}, {}
    for name in ("native_wave", "covered_wave"):
        run = root / name
        initial, d0, m0, s0 = snap(run, 1, name)
        final, d1, m1, s1 = snap(run, 2, name)
        if s0 != 0 or s1 != steps:
            raise ValueError(f"{name} did not use the registered extent")
        np.testing.assert_allclose(list(initial.values()), list(h0.values()), rtol=1.e-11, atol=0)
        np.testing.assert_allclose(list(final.values()), list(h1.values()), rtol=1.e-11, atol=0)
        np.testing.assert_array_equal(m0, mask)
        np.testing.assert_array_equal(m1, mask)
        np.testing.assert_allclose(d0, rho0, rtol=0, atol=3.e-12)
        if name == "native_wave":
            np.testing.assert_allclose(d1, old_final, rtol=0, atol=3.e-12)
        lines = (run / "run.log").read_text().splitlines()
        checked = audit(lines, 6, steps)
        levels = checked["levels"]
        if (not checked["matched"] or set(levels) != {6, 7}
                or any(row["representation"] != "wave" or row["calls"] != steps for row in levels.values())):
            raise ValueError("The matched wave integration was not exercised")
        clocks = [row.split("RAR_FDM_CLOCK_V1", 1)[1].split() for row in lines if "RAR_FDM_CLOCK_V1" in row]
        np.testing.assert_allclose([float(row[9]) for row in clocks if int(row[1]) == 6],
                                   expected, rtol=1.e-10, atol=1.e-13)
        entries = [row.split("RAR_FDM_FFT_TRANSFER_V1", 1)[1].split()
                   for row in lines if "RAR_FDM_FFT_TRANSFER_V1" in row]
        if [tuple(map(int, row[:3])) for row in entries] != [
                (step, 6, region) for step in range(steps) for _ in (1, 2) for region in (1, 2)]:
            raise ValueError(f"{name} lacks complete FFT half-drift measurements")
        data = np.array([row[3:] for row in entries], dtype=float)
        np.testing.assert_allclose(data[:, 0], np.repeat(np.asarray(expected)/2, 4), rtol=1.e-13, atol=0)
        np.testing.assert_array_equal(data[:, 1], np.tile([1352, 2744], 2*steps))
        if not np.isfinite(data).all() or np.max(data[:, -1]) > 1.e-14:
            raise ValueError("Invalid FFT transfer closure")
        total = d1.mean(axis=(1, 2, 3)) - d0.mean(axis=(1, 2, 3))
        np.testing.assert_allclose(total, 0, atol=1.e-12, rtol=0)
        masses[name] = dict(total_mass_change=total.tolist(),
                            refined_mass_change=((d1-d0)[:, mask].sum(axis=1)/mask.size).tolist())
        logs[name] = lines
        fft[name] = data
        force[name] = poisson_force(d1.sum(axis=0), final)

    # The first FFT drift precedes the potential kick, so the state is shared.
    np.testing.assert_allclose(fft["native_wave"][:2], fft["covered_wave"][:2], rtol=0, atol=1.e-18)
    kicks = [line.split("RAR_FDM_COVERED_KICK_V1", 1)[1].split()
             for line in logs["covered_wave"] if "RAR_FDM_COVERED_KICK_V1" in line]
    if [tuple(map(int, row[:3])) for row in kicks] != [(step, 6, 4096) for step in range(steps)]:
        raise ValueError("Wrong covered phase kick count")
    if any("RAR_FDM_COVERED_KICK_V1" in line for line in logs["native_wave"]):
        raise ValueError("Default potential kick unexpectedly touched covered cells")
    updates = np.asarray([row[3:] for row in kicks], dtype=float)
    np.testing.assert_allclose(updates[:, 0], expected, rtol=1.e-13, atol=0)
    if not np.isfinite(updates).all() or np.any(updates[:, 1] <= 0) or np.max(updates[:, 2]) > 1.e-13:
        raise ValueError("The covered kick was absent or changed the wave amplitude")

    names = ("exposed_oct", "interior_oct")
    second = {name: dict(native=float(fft["native_wave"][i+2, 4]),
                         covered=float(fft["covered_wave"][i+2, 4]))
              for i, name in enumerate(names)}
    masks = regions(mask)
    final = {}
    for left, right in (("native_wave", "uniform"), ("covered_wave", "uniform"), ("covered_wave", "native_wave")):
        final[f"{left}_minus_{right}"] = compare_regions(force[left], force[right], masks,
                                                       normalization=force["uniform"])
    return dict(endpoint=endpoint, parent_steps=steps, first_phase_rms_rad=float(updates[0, 1]),
                maximum_amplitude_squared_error=float(updates[:, 2].max()),
                first_drift_same_measured_transfer=True, second_drift_signed_child_transfer=second,
                transfers={name: data[:, 4].reshape(-1, 2).sum(axis=0).tolist() for name,data in fft.items()},
                mass_history=masses, final_forces=final,
                kick_records=updates.tolist())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("archive", type=Path)
    cli.add_argument("uniform", type=Path)
    cli.add_argument("endpoint", type=float)
    args = cli.parse_args()
    print(json.dumps(measure(args.root, args.archive, args.uniform, args.endpoint), indent=2, allow_nan=False))
