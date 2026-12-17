"""Test periodic translation covariance of the independently selected QUMOND parent."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.io import FortranFile, FortranEOFError
from scipy.ndimage import gaussian_filter

from g434_matched_density import grafic_density, snapshot_density
from g434_qumond_parent_target import audit

SHIFT_XYZ = (17, 37, 53)
FIELDS = ("ic_deltab", "ic_velbx", "ic_velby", "ic_velbz", "ic_pvar_00001", "ic_pvar_00002", "ic_pvar_00003")
N = 256


def translate_grafic(source, target, shift_xyz):
    """Translate a periodic x-y-z field with GRAFIC's z-y-x record order."""
    with FortranFile(source, "r") as stream:
        header = stream.read_record(np.uint8)
        if header.size != 48 or tuple(header[:12].view("<i4")) != (N, N, N):
            raise ValueError(f"Invalid parent header in {source}")
        field = np.empty((N, N, N), dtype="<f4")
        for plane in field:
            plane[:] = stream.read_reals("<f4").reshape(N, N)
        try:
            stream.read_record(np.uint8)
        except FortranEOFError:
            pass
        else:
            raise ValueError(f"Unexpected trailing GRAFIC data in {source}")
    if not np.isfinite(field).all():
        raise ValueError(f"Nonfinite parent field in {source}")
    shifted = np.roll(field, shift_xyz[::-1], axis=(0, 1, 2))
    np.testing.assert_array_equal(np.roll(shifted, tuple(-x for x in shift_xyz[::-1]), axis=(0, 1, 2)), field)
    with target.open("xb") as raw:
        with FortranFile(raw, "w") as stream:
            stream.write_record(header)
            for plane in shifted:
                stream.write_record(plane)


def prepare(parent, target):
    target.mkdir()
    for name in FIELDS:
        translate_grafic(parent / name, target / name, SHIFT_XYZ)
    original, original_header = grafic_density(parent / "ic_deltab")
    shifted, shifted_header = grafic_density(target / "ic_deltab")
    for key in original_header:
        np.testing.assert_allclose(original_header[key], shifted_header[key], atol=1.e-14, rtol=1.e-12)
    np.testing.assert_array_equal(np.roll(original, SHIFT_XYZ, axis=(0, 1, 2)), shifted)


def compare(reference, shifted):
    if reference.shape != shifted.shape or reference.ndim != 3 or len(set(reference.shape)) != 1:
        raise ValueError("Expected two full cubic density fields")
    if not np.isfinite(reference).all() or not np.isfinite(shifted).all():
        raise ValueError("Nonfinite density contrast")
    n = len(reference)
    rms = float(np.sqrt(np.mean(reference**2)))
    residual = shifted - reference
    rows = []
    for width in (1, 2, 4):
        first = gaussian_filter(reference, width, mode="wrap")
        second = gaussian_filter(shifted, width, mode="wrap")
        a = np.array(np.unravel_index(np.argmax(first), first.shape))
        b = np.array(np.unravel_index(np.argmax(second), second.shape))
        distance = np.linalg.norm((a-b+n//2)%n-n//2)
        rows.append(dict(sigma_parent_cells=width, original_peak=a.tolist(), recovered_peak=b.tolist(),
                         peak_separation_cells=float(distance), original_peak_contrast=float(first.max()),
                         recovered_peak_contrast=float(second.max()),
                         smoothed_relative_rms=float(np.sqrt(np.mean((second-first)**2)/np.mean(first**2)))))
    return dict(relative_density_rms=float(np.sqrt(np.mean(residual**2))/rms),
                maximum_absolute_density_error=float(np.max(abs(residual))),
                reference_density_rms=rms, reference_peak=float(reference.max()),
                recovered_peak=float(shifted.max()), smoothed_peaks=rows)


def verify(parent, current):
    original_summary = json.loads((parent / "summary.json").read_text())
    summary = audit(current / "rank_0.log", "target")
    np.testing.assert_equal(summary["steps"], original_summary["steps"])
    if summary["stars"] or original_summary["stars"] or summary["sinks"] or original_summary["sinks"]:
        raise ValueError("Unexpected discrete source birth during translation comparison")
    first, fh = snapshot_density(parent / "output_00001/data_00001.h5")
    second, sh = snapshot_density(current / "output_00001/data_00001.h5")
    for key in ("aexp", "omega_m", "omega_b", "boxlen_ini", "h0"):
        np.testing.assert_allclose(fh[key], sh[key], rtol=1.e-10, atol=0.)
    inverse = np.roll(second, tuple(-x for x in SHIFT_XYZ), axis=(0, 1, 2))
    result = dict(shift_cells_xyz=SHIFT_XYZ, reference_aexp=fh["aexp"], translated_aexp=sh["aexp"],
                  reference_gas_mass=fh["gas_mass_code"], translated_gas_mass=sh["gas_mass_code"],
                  translated_evolution=summary, **compare(first, inverse))
    # The numerical discrepancies are scientific results, including a failed
    # covariance check. The receipt records comparison completion, not success.
    result["covariant_at_one_percent"] = bool(result["relative_density_rms"] < .01 and
        all(row["peak_separation_cells"] <= 1 and row["smoothed_relative_rms"] < .01 for row in result["smoothed_peaks"]))
    with (current / "translation.json").open("x") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("prepare", "verify"))
    parser.add_argument("parent", type=Path)
    parser.add_argument("current", type=Path)
    args = parser.parse_args()
    if args.mode == "prepare":
        prepare(args.parent, args.current)
    else:
        verify(args.parent, args.current)


if __name__ == "__main__":
    main()
