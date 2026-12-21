"""Compare three-point velocity residuals in the five archived beam apertures."""
import json
from pathlib import Path
import sys


def residual(values, indices):
    left, middle, right = (values[i] for i in indices)
    return middle - 0.5 * (left + right)


def measure(profile):
    radius = profile["radii_arcsec"]
    if radius != [120, 136, 152, 168, 184]:
        raise ValueError("Expected five equally spaced beam apertures")
    rows = []
    for disc in ("flat", "warped"):
        source = profile["matched_source_positive_hi"][disc]
        qumond = source["qumond_folded_kms"]
        for halo in ("nominal", "profiled"):
            delta = source[f"{halo}_nfw_minus_qumond_kms"]
            if len(qumond) != len(radius) or len(delta) != len(radius):
                raise ValueError("Incomplete beam profile")
            nfw = [q + d for q, d in zip(qumond, delta)]
            for indices in [(0, 1, 2), (1, 2, 3), (2, 3, 4), (0, 2, 4)]:
                q = residual(qumond, indices)
                n = residual(nfw, indices)
                diff = residual(delta, indices)
                if abs(n - q - diff) > 1.e-10:
                    raise ValueError("Residual discrepancy under field subtraction")
                rows.append(dict(disc=disc, halo=halo, radii_arcsec=[radius[i] for i in indices],
                                 q_kms=q, nfw_kms=n, nfw_minus_q_kms=diff))
    return dict(mesh=profile["mesh"], rows=rows)


if __name__ == "__main__":
    profiles = [measure(json.loads(Path(path).read_text())) for path in sys.argv[1:]]
    if [p["mesh"] for p in profiles] != [768, 512]:
        raise ValueError("Expected 250 and 375 pc force grids in order")
    print(json.dumps(profiles, indent=2, allow_nan=False))
