"""Compare fixed and fitted NFW curves on the published Paper I pilot rings."""
import json
from pathlib import Path

import numpy as np

from rar_ring_projection import maps, nfw


def project(gap, responses, prior_widths):
    """Profile a local linear model with optional Gaussian penalties on log halo parameters."""
    design = responses
    target = gap
    if prior_widths is not None:
        design = np.vstack((responses, np.diag(1. / prior_widths)))
        target = np.r_[gap, np.zeros(len(prior_widths))]
    best, _, rank, _ = np.linalg.lstsq(design, target, rcond=1.e-10)
    return float(np.linalg.norm(target-design@best)), int(rank), best


def compare(group, anchor, calibration, covariance, archive):
    r, b, q, w, v, err = (np.array(group[k]) for k in
                         ("r_kpc", "baryon_kms2", "qumond_kms", "rows", "speed_kms", "sigma_kms"))
    low, center, high = calibration["mass_msun"]
    m = np.log10(center)
    widths = np.array([(np.log10(high)-np.log10(low))/2, 0.11])

    def log_gap(log_mass, concentration_offset):
        return nfw(r, b, q, 10**log_mass, concentration_offset)[0]

    def tangents(step):
        return np.column_stack((
            (log_gap(m+step, 0.)-log_gap(m-step, 0.))/(2*step),
            (log_gap(m, step)-log_gap(m, -step))/(2*step),
        ))

    # A sign change of the response columns changes only the fitted displacements.
    tangent = -tangents(1.e-4)
    np.testing.assert_allclose(tangent, -tangents(5.e-5), rtol=1.e-7, atol=1.e-10)
    gap = log_gap(m, 0.)
    sigma = 2*err/(v*np.log(10))
    correlation = (np.eye(len(r)) if covariance == "diagonal"
                   else np.exp(-abs(r[:, None]-r)))
    cov = np.outer(sigma, sigma)*correlation
    hats, norm, _, bend, residual = maps(r, w, cov)
    whitening = np.linalg.solve(np.linalg.cholesky(cov), np.eye(len(r)))
    identity = np.eye(len(r))
    operators = {
        "shape": whitening@(identity-hats[0]),
        "after_slope": whitening@(identity-hats[1]),
        "residual": residual,
        "bends": bend,
    }
    mass_nodes = np.linspace(np.log10(low), np.log10(high), 129)
    concentration_nodes = np.linspace(-.11, .11, 129)
    grid = log_gap(mass_nodes[:, None, None], concentration_nodes[None, :, None])
    result = {}
    for name, operator in operators.items():
        signal, response = operator@gap, operator@tangent
        fixed = float(np.linalg.norm(signal))
        if archive is not None and name in archive:
            np.testing.assert_allclose(fixed, archive[name], rtol=1.e-8, atol=1.e-12)
        finite = {}
        for multiple in (1., 2.):
            width = multiple*widths
            profiled, _, displacement = project(signal, response, width)
            # Integrating linear Gaussian nuisance parameters changes the
            # separation to the same quadratic form as the penalized fit.
            model_cov = cov+(tangent*width)@(tangent*width).T
            models = maps(r, w, model_cov)
            h, mag, _, bw, qr = models
            check = {
                "shape": mag(gap-h[0]@gap),
                "after_slope": mag(gap-h[1]@gap),
                "residual": np.linalg.norm(qr@gap),
                "bends": np.linalg.norm(bw@gap),
            }[name]
            np.testing.assert_allclose(profiled, check, rtol=1.e-9, atol=1.e-12)
            finite[str(int(multiple))] = dict(distance=profiled,
                                             log_halo_shift_dex=displacement.tolist())
        free, rank, _ = project(signal, response, None)
        distances = np.linalg.norm(grid@operator.T, axis=-1)
        i, j = np.unravel_index(distances.argmin(), distances.shape)
        if free > finite["2"]["distance"]+1.e-12 or finite["1"]["distance"] > fixed+1.e-12:
            raise ValueError("Incorrect ordering after allowing a wider halo variation")
        result[name] = dict(fixed=fixed, gaussian=finite, free_linear=free, tangent_rank=rank,
                            bounded_grid_min=float(distances[i, j]),
                            bounded_grid_best=[float(mass_nodes[i]), float(concentration_nodes[j])])
    return dict(galaxy=group["galaxy"], tracer=group["tracer"], **group["setting"],
                anchor=anchor, covariance=covariance, widths_dex=widths.tolist(), metrics=result)


def main():
    root = Path("provenance/results")
    pilot = root/"rar_ring_projection_1759026"
    groups = json.loads((pilot/"rings.json").read_text())
    archival = json.loads((pilot/"distances.json").read_text())
    matched = json.loads((root/"rar_p1_stellar_1760923/calibration.json").read_text())["photometry"]
    results = []
    for group in groups:
        variants = group["photometry"]
        if group["galaxy"] == "NGC7793":
            variants = variants | {key: matched[key] for key in ("integral", "catalogue")}
        for anchor, calibration in variants.items():
            for cov in ("diagonal", "exponential_1kpc"):
                rows = [row for row in archival if all(row[key] == group[key] for key in ("galaxy", "tracer"))
                        and all(row.get(key) == value for key, value in group["setting"].items())
                        and row["anchor"] == anchor and row["covariance"] == cov]
                expected = 0 if anchor in ("integral", "catalogue") else 1
                if len(rows) != expected:
                    raise ValueError("Missing or ambiguous archived case")
                reference = rows[0]["nominal"] if rows else None
                results.append(compare(group, anchor, calibration, cov, reference))
    if len(results) != len(archival)+4:
        raise ValueError("Incomplete coverage")
    with Path("results.json").open("x") as fp:
        json.dump(results, fp, indent=2, allow_nan=False)
        fp.write("\n")


if __name__ == "__main__":
    main()
