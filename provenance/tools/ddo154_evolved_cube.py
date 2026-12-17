"""Forward fold DDO 154 live wave snapshots through matched H I observing beams."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from ddo154_soliton_cube import MODELS as FIXED_MODELS
from ddo154_soliton_cube import registered_profiles, run

ANCHOR = "sparc_m_l_0p5"
HEIGHT = .2
EXTRAS = (("disk_t0", "flattened_kms", 0), ("disk_t80", "flattened_kms", 80),
          ("sphere_t0", "spherical_kms", 0), ("sphere_t80", "spherical_kms", 80))


def project_curves(root, method, series):
    obs = np.loadtxt(root / "iorio.txt")
    kpc_arcsec, fixed = registered_profiles(root, obs)
    angle, base = fixed[ANCHOR, HEIGHT]
    native_kpc = obs[:, 0]*kpc_arcsec
    va = np.interp(angle, np.r_[0, obs[:, 0]], np.r_[0, obs[:, 4]])
    # Reuse the exact equal-radius nodes even after roundoff in the angular conversion.
    native_ix = np.abs(angle[:, None]-obs[:, 0]).argmin(axis=0)
    np.testing.assert_allclose(angle[native_ix], obs[:, 0], rtol=1e-14, atol=0)
    curves = list(base)
    for name, values in series:
        np.testing.assert_allclose(values[0], native_kpc, rtol=1e-13, atol=0)
        np.testing.assert_allclose(values[1]**2, base[FIXED_MODELS.index("nfw")][native_ix]**2+obs[:, 4]**2,
                                   rtol=5e-12, atol=0)
        velocity = np.r_[0., values[2]]
        x = np.r_[0., obs[:, 0]]
        interpolated = PchipInterpolator(x,velocity)(angle) if method == "pchip" else np.interp(angle,x,velocity)
        if np.any(interpolated[1:] < va[1:]) or not np.isfinite(interpolated).all():
            raise ValueError(f"Invalid rotation prediction after pressure correction in {name}")
        curves.append(np.sqrt(interpolated**2-va**2))
    return kpc_arcsec, {(ANCHOR, HEIGHT): (angle, curves)}


def profiles(root, method):
    with (root / "wave_3d_rings.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    series = []
    for name, key, time in EXTRAS:
        selected = [row for row in rows if float(row["time_myr"]) == time]
        values = np.array([[float(row[k]) for k in ("radius_kpc","nfw_reference_kms",key)]
                           for row in selected]).T
        series.append((name,values))
    return project_curves(root,method,series)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("maps", type=Path)
    parser.add_argument("--interpolation", choices=("linear","pchip"), required=True)
    args = parser.parse_args()
    run(args.maps, 24, profile_set=profiles(Path.cwd(),args.interpolation),
        models=(*FIXED_MODELS, *(item[0] for item in EXTRAS)), contrast=("disk_t80","disk_t0"))
