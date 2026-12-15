"""Relative spatial registration and transverse power on the z99 periodic parent."""
import json
from pathlib import Path
import sys

import numpy as np

from lcdm_g434_mode_pairs import BOX, EDGES, N, modes, parent_modes


def diagnose(gas, vector, wave, weight, spacing):
    """Fit the principal cross-phase slope. Positive shift moves the field toward +x,y,z."""
    k = np.asarray(wave, float)
    v = np.asarray(vector)
    if (gas.ndim != 1 or weight.shape != gas.shape or k.shape != (3, len(gas))
            or v.shape != k.shape or not np.isfinite(spacing) or spacing <= 0
            or not all(np.isfinite(a).all() for a in (k, v, weight, gas))
            or np.any(weight <= 0)):
        raise ValueError("Invalid mode arrays")
    k2 = np.sum(k*k, axis=0)
    if np.any(k2 <= 0):
        raise ValueError("Zero wave number")
    dot = np.sum(k*v, axis=0)
    transverse = v - k*(dot/k2)
    total = np.sum(weight*np.sum(abs(v)**2, axis=0))
    cross = -1j*dot*gas.conj()
    w = weight*abs(cross)
    if not total > 0 or not w.sum() > 0:
        raise ValueError("No cross-phase support")
    w /= w.sum()
    phase = np.angle(cross)
    design = (k*spacing).T
    # Within the unwrapped range a pure displacement gives phase = -k.dx.
    root = np.sqrt(w)
    shift, _, rank, singular = np.linalg.lstsq(design*root[:, None], -phase*root, rcond=1.e-10)
    if rank != 3:
        raise ValueError("Insufficient directional support")
    corrected = phase + design @ shift
    return dict(shift_parent_cells_xyz=shift.tolist(),
                transverse_power_fraction=float(np.sum(weight*np.sum(abs(transverse)**2, axis=0))/total),
                phase_cosine=float(w @ np.cos(phase)),
                corrected_phase_cosine=float(w @ np.cos(corrected)),
                weight_outside_half_pi=float(w[abs(phase) >= np.pi/2].sum()),
                design_condition=float(singular[0]/singular[-1]))


def periodic_offset(reference, measured, select, expected_xyz):
    """Find the translation on the whole torus with phase-only correlation."""
    from scipy.fft import irfftn
    n = select.shape[0]
    expected = np.asarray(expected_xyz)
    if (select.shape != (n,n,n//2+1) or select.dtype != bool or n % 2
            or expected.shape != (3,) or expected.dtype.kind not in "iu"
            or measured.shape != reference.shape or reference.shape != (int(select.sum()),)):
        raise ValueError("Invalid phase grid")
    cross = measured*reference.conj()
    active = abs(cross) > 0
    if not active.any() or not np.isfinite(cross).all():
        raise ValueError("Missing finite phase signal")
    spectrum = np.zeros(select.shape, complex)
    spectrum[select] = np.divide(cross, abs(cross), out=np.zeros_like(cross), where=active)
    # Each conjugate mode absent from the real FFT counts twice.
    count = int(np.count_nonzero(spectrum[:,:,0]) + np.count_nonzero(spectrum[:,:,-1])
                + 2*np.count_nonzero(spectrum[:,:,1:-1]))
    score = irfftn(spectrum, workers=1, overwrite_x=True)
    score *= n**3/count
    best = np.unravel_index(score.argmax(), score.shape)
    peak = float(score[best])
    predicted = float(score[tuple(expected[::-1] % n)])
    score[best] = -np.inf
    second = float(score.max())
    def wrap(x):
        return (x + n//2) % n - n//2
    best_xyz = wrap(np.array(best[::-1]))
    residual = wrap(best_xyz-expected)
    unique = peak-second > 1.e-12
    return dict(peak_xyz_cells=best_xyz.tolist(), expected_xyz_cells=expected.tolist(),
                residual_xyz_cells=residual.tolist(), peak_cosine=peak, next_cosine=second,
                expected_cosine=predicted, full_modes=count, unique_peak=unique,
                agrees=bool(unique and not residual.any()))


def component_offsets(gas, vector, select, wave):
    """Test each vector component separately against the z99 gas phases."""
    result = {}
    for axis,q,v in zip("xyz",wave,vector,strict=True):
        # A longitudinal mode has v_j = i k_j A delta with positive A.
        # Exclude k_j=0, where no longitudinal phase can be inferred.
        result[axis] = periodic_offset(gas,-1j*q*v,select,[0,0,0])
    return result


def parent_check(parent, gas, select, wave, expected):
    # The original single-fluid DMO run stored total displacements as ic_posc.
    ref = sum(-1j*q*modes(parent/("ic_posc"+axis), 49, select)
              for axis,q in zip("xyz",wave,strict=True))
    result = periodic_offset(ref, gas, select, expected)
    # Evaluate the known shift even when the best-fitting peak is elsewhere.
    angle = sum(q*dx for q,dx in zip(wave,expected,strict=True)) * (BOX/N)
    result["reference"] = "z49 DMO minus divergence of displacement"
    return result, ref*np.exp(-1j*angle)


def run(root, parent=None, expected=None):
    select, weight, radius, _, wave = parent_modes()
    path = root/"ics/level_008"
    gas = modes(path/"ic_deltab", 99, select)
    anchor = None
    if parent is not None:
        anchor, registered = parent_check(parent, gas, select, wave, expected)
    shells = [dict(min_mode=int(lo), max_mode_exclusive=int(hi))
              for lo, hi in zip(EDGES[:-1], EDGES[1:])]
    offsets = {}
    for prefix in ("ic_posc", "ic_velc", "ic_velb"):
        vector = [modes(path/(prefix+axis), 99, select) for axis in "xyz"]
        offsets[prefix] = component_offsets(gas,vector,select,wave)
        for row in shells:
            use = (radius >= row["min_mode"]) & (radius < row["max_mode_exclusive"])
            row[prefix] = diagnose(gas[use], [a[use] for a in vector],
                                   [a[use] for a in wave], weight[use], BOX/N)
            if anchor is not None:
                row[prefix+"_vs_dmo"] = diagnose(registered[use], [a[use] for a in vector],
                                                 [a[use] for a in wave], weight[use], BOX/N)
    aligned = all(entry["agrees"] for field in offsets.values() for entry in field.values())
    return dict(z=99, level=8, dmo_parent=anchor, reference="ic_deltab",
                component_offsets=offsets, components_aligned=aligned,
                cell_h_inverse_Mpc=BOX/N, shells=shells)


if __name__ == "__main__":
    if len(sys.argv) == 4:
        shift = json.loads(Path(sys.argv[3]).read_text())["domain_shift_base_cells_xyz"]
        report = run(Path(sys.argv[1]), Path(sys.argv[2]), shift)
    elif len(sys.argv) == 2:
        report = run(Path(sys.argv[1]))
    else:
        raise SystemExit("Expected ZOOM_ROOT [DMO_LEVEL_DIR GEOMETRY_JSON]")
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["dmo_parent"] is not None and not report["dmo_parent"]["agrees"]:
        raise SystemExit("DMO parent phase peak ambiguous or displaced")
    if not report["components_aligned"]:
        raise SystemExit("Component phase peak ambiguous or displaced relative to gas")
