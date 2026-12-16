"""Measure time-step changes against the gravity signal at a common epoch."""
import json
from pathlib import Path
import sys

import numpy as np

from paired_wave_coolcheck import BANDS, coarsen, write


def read_pair(root, job, offset, dt):
    fields, clocks, thermals = {}, {}, {}
    for index, model in enumerate(("newtonian", "qumond"), start=offset):
        path = root / f"paired_wave_cooling_{job}_{index}"
        if (path / "case.txt").read_text().split() != [model, dt]:
            raise ValueError(f"Unmatched time-step case: {path}")
        with np.load(path / "full/density.npz") as data:
            clocks[model] = data["clock"]
            fields[model] = coarsen(data["final"])
            fields["initial_" + model] = coarsen(data["initial"])
        audit = json.loads((path / "full/audit.json").read_text())
        thermals[model] = {
            "minimum_T_over_mu": audit["min_T_over_mu"],
            "heating_over_initial_U": audit["cooling"]["sum_code_over_initial_U"],
        }
    np.testing.assert_array_equal(clocks["qumond"], clocks["newtonian"])
    clock = clocks["qumond"]
    np.testing.assert_allclose(np.diff(clock[:, 2]), float(dt), rtol=0., atol=1.e-12)
    np.testing.assert_array_equal(fields["initial_qumond"], fields["initial_newtonian"])
    return clock, fields, thermals


def compare(root, base_job, scan_job):
    cases = ((base_job, 2, "0.01"), (base_job, 0, "0.02"),
             (scan_job, 2, "0.085"), (scan_job, 0, "0.17"))
    spectra, thermals = {}, {}
    for job, offset, dt in cases:
        clock, fields, thermals[dt] = read_pair(root, job, offset, dt)
        if dt == "0.01":
            endpoints = clock[[0, -1], 1:]
            initial = fields["initial_qumond"]
        np.testing.assert_allclose(clock[[0, -1], 1:], endpoints, rtol=0., atol=1.e-11)
        np.testing.assert_array_equal(fields["initial_qumond"], initial)
        spectra[dt] = {model: np.fft.fftn(fields[model], norm="forward")
                       for model in ("newtonian", "qumond")}
        spectra[dt]["difference"] = spectra[dt]["qumond"] - spectra[dt]["newtonian"]
    wave = np.fft.fftfreq(32) * 32
    k2 = sum(axis**2 for axis in np.ix_(wave, wave, wave))
    rows = []
    for lo, hi in BANDS:
        band = (k2 > lo**2) & (k2 <= hi**2)
        signal = np.linalg.norm(spectra["0.01"]["difference"][band])
        if not (signal > 0.):
            raise ValueError("Missing reference gravity difference")
        for dt in ("0.02", "0.085", "0.17"):
            for field in ("newtonian", "qumond", "difference"):
                delta = spectra[dt][field][band] - spectra["0.01"][field][band]
                rows.append(dict(band=f"{lo}_{hi}", dt=dt, reference_dt="0.01",
                                 field=field, modes=int(band.sum()), signal_norm=signal,
                                 abs_difference=np.linalg.norm(delta),
                                 relative_to_gravity_signal=np.linalg.norm(delta)/signal))
    write("response", rows)
    print(json.dumps(dict(final_redshift=1./endpoints[1, 0]-1.,
                          thermals=thermals), indent=2, allow_nan=False))


if __name__ == "__main__":
    path, base_job, scan_job = sys.argv[1:]
    compare(Path(path), base_job, scan_job)
