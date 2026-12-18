"""Descriptive comparison of two fixed-source predictions with Iorio rings."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

SOURCE_SHA = "203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853"
KPC_PER_ARCSEC = 4040 * np.pi / 648000


def main():
    source = Path("iorio.txt")
    if hashlib.sha256(source.read_bytes()).hexdigest() != SOURCE_SHA:
        raise ValueError("Iorio input checksum differs from the archived source")
    table = np.loadtxt(source)
    if table.shape != (26, 12) or not np.isfinite(table).all():
        raise ValueError("Unexpected Iorio table")
    angles = np.arange(60, 391, 30)
    rows = table[np.isin(table[:, 0], angles)]
    np.testing.assert_array_equal(rows[:, 0], angles)
    vr, er, drift, vc, ec = rows[:, [2, 3, 4, 6, 7]].T
    if np.any(er <= 0) or np.any(ec <= 0) or np.max(np.abs(np.hypot(vr, drift) - vc)) > 0.008:
        raise ValueError("Unexpected kinematics or pressure-support columns")
    cases = json.loads(Path("algebraic.json").read_text())["cases"]
    output = []
    details = []
    for height in (0.2, 0.65):
        matching = [c for c in cases if (c["height_kpc"], c["box_kpc"], c["mesh"]) == (height, 64, 1024)]
        if len(matching) != 1:
            raise ValueError("Expected one high-resolution case per thickness")
        case = matching[0]
        np.testing.assert_allclose(case["radii_kpc"], angles * KPC_PER_ARCSEC, rtol=0, atol=1e-12)
        q, alg = (np.array(case[key]) for key in ("q_kms", "algebraic_kms"))
        for angle, radius, vrot, erot, vcirc, ecirc, qv, av in zip(
            angles, case["radii_kpc"], vr, er, vc, ec, q, alg, strict=True
        ):
            details.append(dict(height_kpc=height, angle_arcsec=int(angle), radius_kpc=radius,
                                rotation_kms=vrot, rotation_error_kms=erot, circular_kms=vcirc,
                                circular_error_kms=ecirc, pressure_delta_kms=vcirc-vrot,
                                qumond_kms=qv, algebraic_kms=av,
                                qumond_minus_circular_kms=qv-vcirc,
                                algebraic_minus_circular_kms=av-vcirc))
        residuals = {"qumond": q-vc, "algebraic": alg-vc}
        output.append(dict(height_kpc=height,
                           rms_residual_kms={k: float(np.sqrt(np.mean(v*v))) for k, v in residuals.items()},
                           mean_residual_kms={k: float(np.mean(v)) for k, v in residuals.items()},
                           max_model_difference_kms=float(np.max(np.abs(q-alg))),
                           max_model_difference_over_reported_error=float(np.max(np.abs(q-alg)/ec))))
    with Path("rings.csv").open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=details[0].keys())
        writer.writeheader()
        writer.writerows(details)
    report = {"galaxy": "DDO 154", "distance_mpc": 4.04,
              "n_rings": len(angles), "velocity_target": "Iorio pressure-corrected circular speed",
              "pressure_delta_kms_range": [float(np.min(vc-vr)), float(np.max(vc-vr))],
              "reported_circular_error_kms_range": [float(np.min(ec)), float(np.max(ec))],
              "cases": output,
              "limitations": "Descriptive pilot; shared data and unmodelled model and ring covariance; no significance or independent validation."}
    Path("summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
