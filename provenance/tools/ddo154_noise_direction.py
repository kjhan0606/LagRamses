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


def margins(speeds, pressure2, q, n, cov, basis):
    """Fixed squared-speed correction. Positive squared-distance margin favours Q."""
    speeds = np.asarray(speeds, float)
    pressure2 = np.asarray(pressure2, float)
    if (speeds.shape != (2, 7) or pressure2.shape != (7,) or
            not np.isfinite(speeds).all() or not np.isfinite(pressure2).all()
            or speeds.min() <= 0 or pressure2.min() < 0):
        raise ValueError("Invalid rotation or pressure profile")
    transform = np.linalg.solve(np.linalg.cholesky(basis @ cov @ basis.T), basis)
    v2 = speeds**2 + pressure2
    gap = transform @ np.log10(q/n)
    # Compute in centred coordinates to avoid cancellation of large distances.
    centre = np.log10(v2) - .5*(np.log10(q) + np.log10(n))
    score = 2 * (centre @ transform.T) @ gap
    derivative = (4/np.log(10)) * (speeds/v2) * (gap @ transform)
    return dict(natural=float(score[0]), robust=float(score[1]),
                robust_minus_natural=float(score[1]-score[0]),
                opposite_order=bool(score.min() < 0 < score.max())), derivative


def pressure_test(window, pressure2, q, n, cov, basis):
    result, deriv = margins(window["rotation_kms"], pressure2, q, n, cov, basis)
    # Preserve the shared noise of both estimators, including its sign.
    a = np.r_[deriv[0], np.zeros(7)]
    b = np.r_[np.zeros(7), deriv[1]]
    def propagate(row):
        matrix = row["covariance_kms2"]
        return dict(block_channels=row["block_channels"],
                    natural_sd=uncertainty(a, matrix)["paired_sd"],
                    robust_sd=uncertainty(b, matrix)["paired_sd"],
                    difference=uncertainty(b-a, matrix))
    result["noise"] = {side: [propagate(row) for row in rows]
                       for side, rows in window["sidebands"].items()}
    return result


def run(rings):
    from ddo154_response import library
    if rings["order"] != ["natural", "robust"] or rings["radii_arcsec"] != list(range(120, 301, 30)):
        raise ValueError("Wrong ring order")
    cases, bends, va = library(4040*np.pi/648000, np.loadtxt("iorio.txt"))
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
                        raw = pressure_test(window, np.zeros(7), q, n, cov, basis)
                        corrected = pressure_test(window, va[2:9]**2, q, n, cov, basis)
                        np.testing.assert_allclose(raw["robust_minus_natural"],
                                                   2*result["model_distance"]**2*result["signed_fraction"],
                                                   rtol=1e-9, atol=1e-9)
                        output.append(dict(raw_margin=raw, fixed_pressure_margin=corrected,
                                           height_kpc=key[0], box_kpc=key[1], mesh=key[2],
                                           anchor=anchor, metric=metric, mode=mode,
                                           half_width_kms=window["half_width_kms"], noise=noise, **result))
    return output
