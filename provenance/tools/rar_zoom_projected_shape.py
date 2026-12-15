"""Track fixed-ring shape differences through first-harmonic projection."""
import numpy as np

from rar_zoom_equal_gbar import CASES, projected_profiles


def projected_logs(series, used):
    logs, rejected = {}, {}
    for name in ("qumond", "halo", "native", "gas"):
        values = [series[name][i] for i in np.flatnonzero(used)]
        missing = [int(i) for i in np.flatnonzero(used) if series[name][i] is None]
        if missing:
            rejected[name] = dict(reason="missing_speed", ring_indices=missing)
            continue
        v = np.asarray(values, float)
        if v.shape != (int(used.sum()),) or not np.isfinite(v).all():
            raise ValueError("Invalid projected speed")
        if not (np.all(v>0) or (name=="gas" and np.all(v<0))):
            rejected[name] = dict(reason="zero_or_inconsistent_rotation")
            continue
        # The same log radius and unit conversion cancel in each difference.
        logs[name] = 2*np.log10(abs(v))
    return logs, rejected


def distances(gap, operators):
    result = {name:float(np.linalg.norm(t@gap)) for name,t in operators.items()}
    np.testing.assert_allclose(result["shape"],np.hypot(result["bends"],result["outside_bends"]),
                               rtol=1.e-9,atol=1.e-11)
    return result


def change(before, after, operators):
    if before is None or after is None:
        return None
    out = {}
    for key,t in operators.items():
        a, b = t@before, t@after
        x, y = np.linalg.norm(a), np.linalg.norm(b)
        # Resolve shifts parallel and perpendicular to the input shape.
        along = cosine = transverse = None
        if x>1.e-10:
            unit = a/x
            along = float(unit@(b-a))
            transverse = float(np.linalg.norm(b-unit*(unit@b)))
            if y>1.e-10:
                cosine = float(np.clip(unit@(b/y),-1.,1.))
        out[key] = dict(shift_norm=float(np.linalg.norm(b-a)),signed_parallel_shift=along,
                        perpendicular_shift=transverse,cosine=cosine)
    return out


def frozen_scores(gaps, fits):
    """Apply the gravity-only direction without changing weights after projection."""
    scores = {}
    for name, fit in fits.items():
        if not fit["rank"] or fit["worst_linear_gap_lower"] <= 1.e-10:
            scores[name] = None
            continue
        w = np.asarray(fit["ring_weights_per_dex"])
        scores[name] = {key:float(w @ gap) for key,gap in gaps.items()}
    return scores


def compare_views(report, radius, used, q, controls, shape, bends, other, fits):
    """Keep the same tracer offsets, covariance, radii and case in every comparison."""
    operators = dict(shape=shape,bends=bends,outside_bends=other)
    output = {}
    for dense,view in ((False,"octants"),(True,"all_angles")):
        series = projected_profiles(report, radius, dense=dense)
        if not series:
            continue
        output[view] = {}
        for i,case in enumerate(CASES):
            stages = series[case]
            previous = {"qumond_minus_halo":q[i]-controls[i],
                        "qumond_minus_native":q[i]-controls[-1]}
            rows = {"force":dict(distances={k:distances(g,operators) for k,g in previous.items()})}
            rows["force"]["frozen_scores"] = frozen_scores(previous, fits)
            for name,scores in rows["force"]["frozen_scores"].items():
                if scores is not None:
                    expected = fits[name]["signed_linear_gaps"][i]
                    np.testing.assert_allclose(list(scores.values()), [expected[i],expected[-1]],
                                               atol=1.e-9,rtol=1.e-10)
            for stage,speeds in stages.items():
                logs, rejected = projected_logs(speeds,used)
                gaps = {}
                for left,right in (("qumond","halo"),("qumond","native"),("qumond","gas"),
                                   ("gas","native"),("halo","native")):
                    if left in logs and right in logs:
                        gaps[left+"_minus_"+right] = logs[left]-logs[right]
                if len(gaps)==5:
                    np.testing.assert_allclose(gaps["qumond_minus_gas"],gaps["qumond_minus_halo"]
                        +gaps["halo_minus_native"]-gaps["gas_minus_native"],atol=1.e-13,rtol=0.)
                rows[stage] = dict(rejected=rejected, frozen_scores=frozen_scores(gaps,fits),
                    distances={k:distances(g,operators) for k,g in gaps.items()},
                    from_previous={k:change(previous.get(k),g,operators) for k,g in gaps.items()},
                    replace_native_with_gas=change(gaps.get("qumond_minus_native"),
                                                   gaps.get("qumond_minus_gas"),operators))
                previous = gaps
            output[view][case] = rows
    return output
