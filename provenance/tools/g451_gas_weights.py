"""Sensitivity of native G451 streaming accelerations to gas density weights."""
import math

import numpy as np

from g451_equal_acceleration import MODELS, interpolate
from g451_force_ordering import simultaneous_sign
from ramses_snapshot_units import M_PER_KPC


def ring_weights(row):
    """Validate the first two azimuthal moments in the same stellar frame."""
    radius = row["radius_kpc"]
    result = dict(radius_kpc=radius, status="unmeasured", tagged_shift_dex=None)
    if "gas_tracer" not in row:
        return result
    speed, sigma = row["vphi_kms"], row["sigma_phi_kms"]
    if (not all(map(math.isfinite, (radius, speed, sigma))) or radius <= 0 or sigma < 0
            or not math.isclose(row["g_rot"], (1000*speed)**2/(radius*M_PER_KPC), rel_tol=1e-10)):
        raise ValueError("Inconsistent native ring or rotation units")
    parts = []
    for name in ("tagged", "untagged"):
        part = row["gas_tracer"][name]
        f, v, s = (part[key] for key in ("sampled_density_fraction", "mean_vphi_km_s", "sigma_vphi_km_s"))
        if not 0 <= f <= 1:
            raise ValueError("Invalid tracer weight")
        if f == 0:
            if v is not None or s is not None:
                raise ValueError("Empty component has measured moments")
            v = s = 0.
        elif v is None or s is None or not math.isfinite(v) or not math.isfinite(s) or s < 0:
            raise ValueError("Invalid tracer moments")
        parts.append((f, v, s))
    (f, t, st), (u, other, su) = parts
    between = f*u*(t-other)**2
    # Central variance is safer than subtracting two large raw moments.
    if (not math.isclose(f+u, 1., rel_tol=1e-12)
            or not math.isclose(f*t+u*other, speed, rel_tol=1e-10, abs_tol=1e-11)
            or not math.isclose(f*st**2+u*su**2+between, sigma**2, rel_tol=1e-9, abs_tol=1e-18)):
        raise ValueError("Tracer moments do not reconstruct the native ring")
    result.update(tagged_fraction=f, all_kms=speed, tagged_kms=t if f else None,
                  untagged_kms=other if u else None,
                  between_mean_variance_fraction=between/sigma**2 if sigma else None,
                  # |t-speed| <= sigma sqrt(u/f). A strict excess over
                  # this fraction rules out a change of sign from weighting.
                  sign_guaranteed_above_fraction=sigma**2/(sigma**2+speed**2) if sigma or speed else None)
    if not f:
        result["status"] = "absent"
    elif speed*t <= 0:
        result["status"] = "reversed_or_zero"
    else:
        result.update(status="same_sign", tagged_shift_dex=2*(math.log10(abs(t))-math.log10(abs(speed))))
    return result


def weight_ordering(profiles, pair, log_bounds):
    """Find open intervals with the same sign of Q-L on both resolutions."""
    evidence, curves = {}, {}
    for level, segments in pair.items():
        evidence[level], curves[level] = {}, {}
        for m in MODELS:
            s = segments[m]
            rings = {r["radius_kpc"]: r for r in profiles[level]["models"][m]["rings"]}
            rows = [ring_weights(rings[r]) for r in s.radii]
            evidence[level][m] = rows
            weights = [s.weights(x) for x in log_bounds]
            native = s.native[1]
            def endpoints(values):
                return np.stack([interpolate(values[None, :], w)[0] for w in weights], axis=-1)
            curves[level][m] = [endpoints(native)]
            if all(r["status"] == "same_sign" for r in rows):
                shift = np.array([r["tagged_shift_dex"] for r in rows])
                curves[level][m].extend(endpoints(native + shift*mask) for mask in ((1, 1), (1, 0), (0, 1)))

    def intervals(indices):
        # Mix weights independently at each endpoint. Extremes of log V^2
        # are attained by the two pure choices when the signs agree.
        differences = []
        for models in curves.values():
            l, q = (np.stack([models[m][i] for i in indices]) for m in MODELS)
            differences.append(q[:, :, None, None, :] - l[None, None, :, :, :])
        return dict(q_above_l=simultaneous_sign(differences, 1, log_bounds),
                    q_below_l=simultaneous_sign(differences, -1, log_bounds))

    supported = all(len(track) == 4 for models in curves.values() for track in models.values())
    return dict(status="evaluated" if supported else "no_common_signed_tracer_support",
                rings=evidence, all_gas_m_s2=intervals([0]),
                tagged_m_s2=intervals([1]) if supported else None,
                independent_weights_m_s2=intervals(range(4)) if supported else None)
