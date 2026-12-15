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


def run(root):
    select, weight, radius, _, wave = parent_modes()
    path = root/"ics/level_008"
    gas = modes(path/"ic_deltab", 99, select)
    shells = [dict(min_mode=int(lo), max_mode_exclusive=int(hi))
              for lo, hi in zip(EDGES[:-1], EDGES[1:])]
    for prefix in ("ic_posc", "ic_velc", "ic_velb"):
        vector = [modes(path/(prefix+axis), 99, select) for axis in "xyz"]
        for row in shells:
            use = (radius >= row["min_mode"]) & (radius < row["max_mode_exclusive"])
            row[prefix] = diagnose(gas[use], [a[use] for a in vector],
                                   [a[use] for a in wave], weight[use], BOX/N)
    return dict(z=99, level=8, reference="ic_deltab", cell_h_inverse_Mpc=BOX/N, shells=shells)


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2, allow_nan=False))
