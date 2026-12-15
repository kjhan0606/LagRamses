"""Project a change of imaging weights onto fixed DDO 154 gravity contrasts."""
import json
from pathlib import Path

import numpy as np


def project(speeds, model_gap, cov, basis):
    """Speeds are natural then robust. Gap is log10(QUMOND V² / NFW V²)."""
    speeds = np.asarray(speeds, float)
    if speeds.shape != (2, 7) or not np.isfinite(speeds).all() or speeds.min() <= 0:
        raise ValueError("Invalid paired speeds")
    np.testing.assert_allclose(basis.sum(axis=1), 0, atol=1e-12)
    transform = np.linalg.solve(np.linalg.cholesky(basis @ cov @ basis.T), basis)
    gap = transform @ model_gap
    size = np.linalg.norm(gap)
    if not np.isfinite(size) or size < 1e-10:
        raise ValueError("Unresolved model direction")
    natural, robust = speeds
    delta = 2*np.log10(robust/natural)
    weights = (gap @ transform) / size**2
    fraction = weights @ delta
    gradient = 2/np.log(10)*np.r_[-weights/natural, weights/robust]
    return dict(model_distance=float(size), signed_fraction=float(fraction),
                perpendicular_distance=float(np.linalg.norm(transform @ delta - fraction*gap)),
                weights=weights.tolist()), gradient


def uncertainty(gradient, matrix):
    c = np.asarray(matrix, float)
    if c.shape != (14, 14) or not np.isfinite(c).all() or not np.allclose(c, c.T, atol=1e-12, rtol=1e-12):
        raise ValueError("Invalid paired covariance")
    eig = np.linalg.eigvalsh(c)
    if eig[0] < -1e-11*max(eig[-1], 0):
        raise ValueError("Indefinite paired covariance")
    paired = gradient @ c @ gradient
    separate = sum(gradient[s] @ c[s, s] @ gradient[s] for s in (slice(7), slice(7, 14)))
    return dict(paired_sd=float(np.sqrt(max(0, paired))),
                independent_sd=float(np.sqrt(max(0, separate))))


def run(rings):
    from ddo154_response import library
    if rings["order"] != ["natural", "robust"] or rings["radii_arcsec"] != list(range(120, 301, 30)):
        raise ValueError("Wrong ring order")
    cases, bends, _ = library(4040*np.pi/648000, np.loadtxt("iorio.txt"))
    archive = json.loads(Path("profile.json").read_text())
    obs = archive["observations"]["circular"]
    output = []
    for setting in archive["settings"]:
        key = tuple(setting[k] for k in ("height_kpc", "box_kpc", "mesh"))
        models = cases[key]
        q = models["qumond"][2:9]
        for anchor in ("sparc_m_l_0p5", "zhang_photometry"):
            n = models[anchor][2:9]
            for metric, c in obs["cov_dex2"].items():
                for mode, basis in (("free_scale", np.diff(np.eye(7), axis=0)), ("bends", bends)):
                    cov = np.asarray(c)
                    ref = setting["scores"]["circular"][anchor][metric][mode]
                    for label, v2 in (("qumond", q), ("nominal_nfw", n)):
                        residual = basis @ np.log10(np.square(obs["speed_kms"])/v2)
                        distance = np.linalg.norm(np.linalg.solve(np.linalg.cholesky(basis @ cov @ basis.T), residual))
                        np.testing.assert_allclose(distance, ref[label], atol=1e-9, rtol=1e-8)
                    for window in rings["windows"]:
                        result, grad = project(window["rotation_kms"], np.log10(q/n), cov, basis)
                        noise = {side: [dict(block_channels=row["block_channels"],
                                            **uncertainty(grad, row["covariance_kms2"])) for row in rows]
                                 for side, rows in window["sidebands"].items()}
                        output.append(dict(height_kpc=key[0], box_kpc=key[1], mesh=key[2],
                                           anchor=anchor, metric=metric, mode=mode,
                                           half_width_kms=window["half_width_kms"], noise=noise, **result))
    return output
