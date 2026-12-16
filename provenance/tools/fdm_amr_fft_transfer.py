"""Summarize native FFT transfer records and matched HJM face exchanges."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_fdm_clock import audit
from check_fdm_interface_flux import audit_flux


def measure(root, clock_file, steps):
    previous = json.loads(clock_file.read_text())
    expected = previous["histories"]["wave64"]["parent_intervals"][:steps]
    logs = {}
    for name, representation in (("all_wave", "wave"), ("hjm_wave", "hjm")):
        lines = (root / name / "run.log").read_text().splitlines()
        clocks = audit(lines, 6, steps)
        levels = clocks["levels"]
        if (not clocks["matched"] or set(levels) != {6, 7}
                or levels[6]["representation"] != representation
                or levels[7]["representation"] != "wave" or levels[7]["calls"] != steps):
            raise ValueError(f"{name} did not use the matched synchronous integration")
        rows = [line.split("RAR_FDM_CLOCK_V1", 1)[1].split()
                for line in lines if "RAR_FDM_CLOCK_V1" in line]
        dt = [float(row[9]) for row in rows if int(row[1]) == 6]
        np.testing.assert_allclose(dt, expected, atol=1.e-13, rtol=1.e-10)
        logs[name] = lines

    entries = [line.split("RAR_FDM_FFT_TRANSFER_V1", 1)[1].split()
               for line in logs["all_wave"] if "RAR_FDM_FFT_TRANSFER_V1" in line]
    if [tuple(map(int, row[:3])) for row in entries] != [
            (step, 6, region) for step in range(steps) for _ in range(2) for region in (1, 2)]:
        raise ValueError("Wrong FFT transfer diagnostics sequence")
    values = np.asarray([list(map(float, row[3:])) for row in entries])
    if values.shape != (4*steps, 9) or not np.isfinite(values).all():
        raise ValueError("Incomplete native FFT transfer records")
    np.testing.assert_allclose(values[:, 0], np.repeat(np.array(expected)/2, 4), atol=1.e-14, rtol=1.e-13)
    np.testing.assert_array_equal(values[:, 1], np.tile([1352, 2744], 2*steps))
    regions = {}
    keys = ("parent_signed", "parent_unsigned", "child_signed", "child_unsigned",
            "absolute_parent_child_mismatch", "absolute_initial_mass_offset",
            "absolute_mismatch_after_accounting_for_initial_offset")
    for i, name in enumerate(("boundary_oct", "interior_oct")):
        region = values[i::2, 2:]
        summaries = dict(zip(keys, region.sum(axis=0).tolist(), strict=True))
        if summaries["child_unsigned"] <= 0:
            raise ValueError(f"{name} has no observed FFT child transfer")
        if np.any(region[:, -1] > 1.e-14 + 1.e-7*region[:, 3]):
            raise ValueError(f"{name} child rescale did not match its measured parent change")
        regions[name] = dict(octs=int(values[i, 1]), **summaries)

    flux = audit_flux(logs["hjm_wave"], steps, 7)
    np.testing.assert_array_equal([sum(row["face_counts"]) for row in flux], 6144)
    if max(abs(row["closure_over_unsigned"]) for row in flux) > 1.e-6:
        raise ValueError("HJM CN face flux and parent credits do not close")
    totals = dict(
        signed_mass=float(sum(sum(row["signed_face_mass"]) for row in flux)),
        unsigned_mass=float(sum(sum(row["unsigned_face_mass"]) for row in flux)),
        max_absolute_closure_over_unsigned=max(abs(row["closure_over_unsigned"]) for row in flux),
    )
    return dict(parent_steps=steps, parent_intervals=expected, fft_reflux_by_region=regions,
                hjm_interface=totals, fft_log=entries)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("clock_file", type=Path)
    cli.add_argument("steps", type=int)
    args = cli.parse_args()
    print(json.dumps(measure(args.root, args.clock_file, args.steps), indent=2, allow_nan=False))
