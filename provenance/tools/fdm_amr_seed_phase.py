"""Compare the saved all-wave AMR seed with a coincident uniform lattice."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from analyze_qumond_spherical_reference import read_uniform_gravity_fields
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates
from rar_zoom_source import CHILD, fdm_layout


FIELDS = ("psi_re", "psi_im")


def load_patch(path, reference_path):
    with h5py.File(path, "r") as amr, h5py.File(reference_path, "r") as reference:
        a, b = (snapshot["header"].attrs for snapshot in (amr, reference))
        keys = ("aexp", "time", "boxlen", "omega_m", "omega_b", "nstep_coarse", "nboundary")
        np.testing.assert_allclose([a[k].item() for k in keys], [b[k].item() for k in keys],
                                   rtol=1e-12, atol=0)
        if (a["nstep_coarse"].item(), a["nboundary"].item(), a["boxlen"].item()) != (0, 0, 1.):
            raise ValueError("Expected an unevolved periodic unit box")
        level = int(a["nlevelmax"].item())
        if (a["levelmin"].item(), b["levelmin"].item(), b["nlevelmax"].item()) != (
                level-1, level, level):
            raise ValueError("Expected two AMR levels and a coincident uniform reference")
        wave = [fdm_layout(p, h) for p, h in ((path, amr), (reference_path, reference))]
        if (any(w["first_wave_level"] != 0 for w in wave)
                or wave[0]["axion_mass_ev"] != wave[1]["axion_mass_ev"]
                or any("particles" in h for h in (amr, reference))):
            raise ValueError("Expected matching pure-wave models")
        group = amr[f"amr/level_{level}"]
        centres = np.column_stack([group[f"xg_{axis}"][:] for axis in (1, 2, 3)])
        parent = grid_parent_coordinates(centres, level)
        if np.any(group["son_flag"][:] != 0) or len(np.unique(parent, axis=0)) != len(parent):
            raise ValueError("Invalid finest AMR mesh")
        fields = amr[f"gravity/level_{level}"]
        values = fields[FIELDS[0]][:] + 1j*fields[FIELDS[1]][:]
        if values.shape != (8*len(parent),):
            raise ValueError("Unexpected AMR wave layout")
        return level, tuple((2*parent[:, None, :]+CHILD).reshape(-1, 3).T), values


def rms(values):
    return float(np.sqrt(np.mean(np.abs(values)**2)))


def half_turn_difference(a, b):
    """Wrapped phase of a relative to b, independent of amplitude."""
    return np.angle(a*b.conj())


def report(patch_path, reference_path):
    level, indices, fine_wave = load_patch(patch_path, reference_path)
    (real, imag), _, _, n = read_uniform_gravity_fields(reference_path, FIELDS)
    reference = real + 1j*imag
    if (n != 2**level or not np.isfinite(fine_wave).all() or np.any(np.abs(fine_wave) == 0)
            or np.any(np.abs(reference) == 0)):
        raise ValueError("Invalid wave samples for a phase comparison")
    selected = np.zeros(reference.shape, dtype=bool)
    selected[indices] = True
    if not 0 < selected.mean() < 1:
        raise ValueError("Expected a partial fine patch")
    wave = np.zeros_like(reference)
    wave[indices] = fine_wave
    ref_patch = reference[indices]
    # Remove the box-independent gauge before comparing phases at equal coordinates.
    offset = np.angle(np.mean(np.exp(1j*half_turn_difference(fine_wave, ref_patch))))
    error = half_turn_difference(fine_wave*np.exp(-1j*offset), ref_patch)
    results = dict(level=level, fine_cells=len(fine_wave), phase_gauge_rad=float(offset),
                   phase_error_rms_rad=rms(error), phase_error_max_rad=float(np.max(np.abs(error))),
                   density_error_rms=rms(np.abs(fine_wave)**2-np.abs(ref_patch)**2),
                   density_contrast_rms=rms(np.abs(ref_patch)**2-np.mean(np.abs(reference)**2)))
    groups = {"same_coarse_parent": [], "different_coarse_parents": []}
    for axis in range(3):
        keep = selected & np.roll(selected, -1, axis=axis)
        orient = [1, 1, 1]
        orient[axis] = n
        sibling = (np.arange(n).reshape(orient) % 2 == 0)
        actual = wave.conj()*np.roll(wave, -1, axis=axis)
        control = reference.conj()*np.roll(reference, -1, axis=axis)
        for key, location in zip(groups, (sibling, ~sibling), strict=True):
            take = keep & location
            groups[key].append((actual[take], control[take]))
    results["fine_face_pairs"] = {}
    for region, chunks in groups.items():
        actual, control = (np.concatenate(values) for values in zip(*chunks, strict=True))
        if not len(control):
            raise ValueError(f"No valid face pairs in {region}")
        results["fine_face_pairs"][region] = dict(
            count=len(control), phase_increment_amr_rms_rad=rms(np.angle(actual)),
            phase_increment_uniform_rms_rad=rms(np.angle(control)),
            phase_increment_error_rms_rad=rms(half_turn_difference(actual, control)),
            current_amr_rms_over_uniform=rms(actual.imag)/rms(control.imag),
            current_difference_rms_over_uniform=rms(actual.imag-control.imag)/rms(control.imag))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("patch", type=Path)
    parser.add_argument("reference", type=Path)
    args = parser.parse_args()
    print(json.dumps(report(args.patch, args.reference), indent=2, allow_nan=False))
