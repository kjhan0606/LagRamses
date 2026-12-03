"""Measure how periodic boundaries change the matched NGC 2403 shape comparison."""

import argparse
import json
from pathlib import Path

import numpy as np

from ngc2403_joint_shape import contrasts, radial_tests, scores, shape_coordinates
from ngc2403_radial_contrast import BOX_CURVES, HALO_CURVES, read_rings


BOXES = (64, 96, 128, 192, 256)


def compare(calibrated, periodic):
    results = []
    for ml in (.5, .7):
        reference = np.sort(calibrated[calibrated["stellar_ml"] == ml], order="radius_kpc")
        radius, observed, errors = (reference[k] for k in ("radius_kpc", "vobs", "sigma_vobs"))
        if len(radius) != 64:
            raise ValueError("Expected all 64 SPARC rings")
        halo_v2 = reference["vnfw"]**2 - reference["vbar"]**2
        if np.any(halo_v2 <= 0):
            raise ValueError("Expected a positive photometric halo contribution")
        views = {}
        for box in BOXES:
            rows = periodic[(periodic["stellar_ml"] == ml) & (periodic["box_kpc"] == box)
                            & (periodic["model"] == "vqumond")]
            rows = np.sort(rows, order="radius_kpc")
            for key, expected in (("radius_kpc", radius), ("vobs_km_s", observed), ("sigma_vobs_km_s", errors)):
                np.testing.assert_array_equal(rows[key], expected)
            if box == 256:
                np.testing.assert_allclose(rows["vmodel_km_s"], reference["vqumond"], rtol=1e-12)
                np.testing.assert_allclose(rows["gbar_m_s2"], reference["gbar_m_s2"], rtol=1e-12)
            # At fixed radius, baryonic speed squared scales with the baryonic acceleration.
            baryon_v2 = reference["vbar"]**2 * rows["gbar_m_s2"]/reference["gbar_m_s2"]
            views[box] = (2*np.log10(rows["vmodel_km_s"]) - np.log10(radius),
                          np.log10(baryon_v2 + halo_v2) - np.log10(radius))

        q_ref, n_ref = views[256]
        observed_log_g = 2*np.log10(observed) - np.log10(radius)
        sigma = 2*errors/(np.log(10)*observed)
        for kind, width, origin, label in radial_tests(radius):
            if label is not None:
                continue
            windows, _ = contrasts(radius, width, origin)
            transform = shape_coordinates(windows, np.diag(sigma))
            for box, (q, nfw) in views.items():
                metrics = scores(transform, observed_log_g, q, nfw)
                results.append(dict(stellar_ml=ml, box_kpc=box, radial_scope=kind, width_kpc=width,
                                    origin_kpc=origin, shape_rank=len(transform), **metrics,
                                    qumond_shift_from_256=np.linalg.norm(transform @ (q-q_ref)),
                                    nfw_shift_from_256=np.linalg.norm(transform @ (nfw-n_ref)),
                                    model_difference_shift_from_256=np.linalg.norm(
                                        transform @ ((q-nfw)-(q_ref-n_ref)))))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    calibrated, halo_hash = read_rings(HALO_CURVES)
    periodic, box_hash = read_rings(BOX_CURVES)
    report = dict(scope="Fixed 0.125 kpc cells, independent marginal velocity errors, nominal photometric NFW halo.",
                  input_sha256={HALO_CURVES: halo_hash, BOX_CURVES: box_hash},
                  comparisons=compare(calibrated, periodic))
    with args.output.open("x") as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
