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


def halo_ranges(bar, radii, response, qumond, mass_limits):
    """Enclose signed NFW minus QUMOND shape differences throughout the halo range."""
    import numpy as np
    from ngc2403_external_halo import dm_v2, halo_structure, M_PER_KPC

    triples = [(0, 1, 2), (1, 2, 3), (2, 3, 4), (0, 2, 4)]
    coeff = np.zeros((len(triples), len(qumond)))
    for row, (i, j, k) in zip(coeff, triples):
        row[[i, j, k]] = [-0.5, 1., -0.5]
    weights = coeff @ response
    plus = np.maximum(weights, 0.).T
    minus = np.minimum(weights, 0.).T
    target = coeff @ qumond
    n = 1024
    masses = np.geomspace(*mass_limits, n+1)
    offsets = np.linspace(-.11, .11, n+1)[:, None]
    baryon_v2 = bar * radii * M_PER_KPC / 1.e6
    low = np.full(len(triples), np.inf)
    high = -low.copy()
    sampled_low = low.copy()
    sampled_high = high.copy()
    previous = None
    for mass in masses:
        r200, concentration = halo_structure(mass, offsets)
        if radii.max() >= r200:
            raise ValueError("The concentration bound requires all knots inside r200")
        speed = np.sqrt(baryon_v2 + dm_v2(radii, mass, r200, concentration))
        points = speed @ weights.T - target
        sampled_low = np.minimum(sampled_low, points.min(axis=0))
        sampled_high = np.maximum(sampled_high, points.max(axis=0))
        if previous is not None:
            # At every knot the circular speed increases with halo mass and
            # concentration offset. A signed velocity contrast need not do so.
            if np.any(speed < previous) or np.any(np.diff(speed, axis=0) < 0):
                raise ValueError("Corner ordering failed")
            left, right = previous[:-1], speed[1:]
            low = np.minimum(low, (left @ plus + right @ minus - target).min(axis=0))
            high = np.maximum(high, (right @ plus + left @ minus - target).max(axis=0))
        previous = speed
    pad = 1.e-8
    low -= pad
    high += pad
    if not np.all((low <= sampled_low) & (sampled_high <= high)):
        raise ValueError("Parameter enclosure misses a sampled contrast")
    return [dict(indices=t, lower_kms=a, sampled_min_kms=b, sampled_max_kms=c, upper_kms=d)
            for t, a, b, c, d in zip(triples, low, sampled_low, sampled_high, high)]
