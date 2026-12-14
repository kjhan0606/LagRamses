"""Check the uniform periodic Strang step using the saved kick potential."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from check_fdm_grafic_phase import read_uniform_gravity_fields


def propagate(wave, phi, dt, hbar):
    """Discrete seven-point symbol in a unit box with supercomoving time."""
    n = len(wave)
    if (wave.shape != (n, n, n) or phi.shape != wave.shape or not np.isfinite(wave).all()
            or not np.isfinite(phi).all() or not np.isfinite([dt, hbar]).all()
            or dt < 0 or hbar <= 0):
        raise ValueError("Invalid wave step")
    lap = -4 * n**2 * np.sin(np.pi * np.fft.fftfreq(n))**2
    half = np.exp(.25j * dt * hbar * (lap[:, None, None] + lap[None, :, None] + lap[None, None, :]))

    def drift(state):
        return np.fft.ifftn(half * np.fft.fftn(state))

    return drift(drift(wave) * np.exp(-1j * dt * phi / hbar))


def assess(initial, final, phi, elapsed, previous, hbar, *, allow_equal=False):
    if elapsed <= 0 or final.shape != initial.shape or not np.isfinite(final).all():
        raise ValueError("Invalid endpoint or elapsed time")
    expected = propagate(initial, phi, elapsed, hbar)
    lagged = propagate(initial, phi, previous, hbar)
    norm = np.linalg.norm(initial)
    if not 0 < norm < np.inf:
        raise ValueError("Invalid wave norm")

    def distance(a, b):
        # The constant potential mode affects only an unobservable global phase.
        align = np.exp(1j * np.angle(np.vdot(b, a)))
        return float(np.linalg.norm(a - align*b) / norm)

    gain = distance(expected, initial)
    error = distance(final, expected)
    old_error = distance(final, lagged)
    mass_error = float(abs((np.linalg.norm(final)/norm)**2 - 1))
    report = dict(elapsed=elapsed, previous_dt=previous, expected_change_l2=gain,
                  elapsed_error_l2=error, previous_dt_error_l2=old_error,
                  mass_relative_error=mass_error)
    if not np.isfinite(list(report.values())).all() or mass_error > 1e-10 or gain <= 1e-10:
        raise ValueError(f"Unresolved or nonconservative FDM step: {report}")
    tolerance = min(1e-7, 1e-4 * gain)
    if error <= tolerance and old_error <= tolerance:
        if allow_equal and elapsed == previous:
            report["clock"] = "equal_intervals"
            return report
        raise ValueError(f"Indistinguishable wave clocks: {report}")
    if error > tolerance:
        if old_error > tolerance:
            raise ValueError(f"Neither wave clock matches: {report}")
        report["clock"] = "previous_interval"
    else:
        report["clock"] = "elapsed_interval"
    return report


def read_step(root, start=0):
    info = json.loads((root/"summary.json").read_text())
    clocks = []
    waves = []
    for index in (start+1, start+2):
        path = root/f"output_{index:05d}/data_{index:05d}.h5"
        with h5py.File(path, "r") as handle:
            a = handle["header"].attrs
            level = int(np.asarray(a["levelmin"]).item())
            if int(np.asarray(a["nstep_coarse"]).item()) != index-1:
                raise ValueError("Expected consecutive snapshots")
            clocks.append([float(np.asarray(a["time"]).item()),
                           *(float(np.asarray(a[k]).reshape(-1)[level-1]) for k in ("dtold","dtnew"))])
        names = ("psi_re", "psi_im") if index == start+1 else ("psi_re", "psi_im", "phi")
        data, _, box, n = read_uniform_gravity_fields(path, names)
        if box != 1 or n != info["mesh"]:
            raise ValueError("Inconsistent mesh")
        waves.append(data[0] + 1j*data[1])
    (t0, _, previous), (t1, old, dt) = clocks
    if not np.isfinite(clocks).all() or previous != old or not np.isclose(t1-t0, dt, rtol=1e-10, atol=0):
        raise ValueError("Inconsistent snapshot clocks")
    return assess(*waves, data[2], dt, previous, info["hbar_code"], allow_equal=start>0)


if __name__ == "__main__":
    print(json.dumps(read_step(Path(sys.argv[1])), indent=2, allow_nan=False))
