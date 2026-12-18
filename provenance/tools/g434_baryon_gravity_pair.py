"""Compare two matched baryon-only gravity runs on their common parent grid."""
import json
import sys
from pathlib import Path

import h5py
import numpy as np

from g434_matched_thermal import refmap
from g434_matched_velocity import snapshot_gas_moments


def load(path, mask, mond):
    with h5py.File(path, "r") as snapshot:
        header = snapshot["header"].attrs
        if bool(header["qumond_force_enabled"].item()) != mond:
            raise ValueError("Gravity switch does not match the requested branch")
        step = int(header["nstep_coarse"].item())
    grid, header = snapshot_gas_moments(path, include_forces=True)
    mass = grid[0, mask]
    mean_mass = float(grid[0].mean())
    result = {
        "density_contrast": (mass / mean_mass - 1)[None, :],
        "velocity_km_s": grid[1:4, mask] / mass,
        "specific_thermal_km2_s2": (grid[4, mask] / ((5 / 3 - 1) * mass))[None, :],
        "force_km_s2": grid[5:8, mask] / mass,
    }
    return header, step, float(mass.sum()), result


def metrics(q, n):
    output = {}
    for name in q:
        x, y = q[name], n[name]
        if x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
            raise ValueError(f"Incompatible field {name}")
        xc = x - x.mean(axis=1, keepdims=True)
        yc = y - y.mean(axis=1, keepdims=True)
        rms = lambda z: float(np.sqrt(np.mean(np.sum(z * z, axis=0))))
        sx, sy = rms(xc), rms(yc)
        corr = float(np.mean(np.sum(xc * yc, axis=0)) / (sx * sy)) if sx and sy else None
        if corr is not None and abs(corr) > 1 + 1e-12:
            raise ValueError("Invalid field correlation")
        output[name] = dict(qumond_rms=rms(x), newtonian_rms=rms(y), difference_rms=rms(x-y),
                            centered_difference_rms=rms(xc-yc), centered_correlation=corr)
    return output


def main(qpath, npath, maskpath, output):
    mask, _ = refmap(maskpath)
    mask = mask.astype(bool)
    if int(mask.sum()) != 15116:
        raise ValueError("Unexpected original Group 434 mask")
    hq, sq, mq, q = load(qpath, mask, True)
    hn, sn, mn, n = load(npath, mask, False)
    for key in ("aexp", "omega_m", "omega_b", "h0", "box_mpc_h", "physical_box_kpc"):
        np.testing.assert_allclose(hq[key], hn[key], rtol=1e-9, atol=0,
                                   err_msg=f"Mismatched {key}; a common epoch is required")
    result = dict(aexp=hq["aexp"], redshift=1/hq["aexp"]-1, mask_cells=int(mask.sum()),
                  coarse_step=dict(qumond=sq, newtonian=sn),
                  gas_mass_code=dict(qumond=mq, newtonian=mn), fields=metrics(q, n),
                  scope="Fixed initial LCDM-selected region, projected to the level-8 parent grid; not a galaxy rotation curve.")
    with Path(output).open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main(*(Path(arg) for arg in sys.argv[1:]))
