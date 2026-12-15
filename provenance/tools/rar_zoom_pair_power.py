"""Conditional linear separation of paired bends with full ring covariance."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from ngc1744_separation import separate
from ngc2403_joint_shape import shape_coordinates
from rar_zoom_equal_gbar import CASES, design, paired_features


def separation(t, q, controls, cov):
    """Give a common ring statistic and verify both noise and worst-case gap."""
    if not len(t):
        return dict(status="no_independent_contrasts", rank=0)
    np.testing.assert_allclose(t @ cov @ t.T, np.eye(len(t)), atol=1.e-9, rtol=0.)
    # Differences from one common profile suppress large log-unit offsets.
    qt, ht = ((q-q[0]) @ t.T, (controls-q[0]) @ t.T)
    distance = np.linalg.norm(qt[:, None]-ht, axis=2)
    fit = separate(qt, ht, np.eye(len(t)))
    weights = np.asarray(fit["weights"]) @ t
    noise = float(weights @ cov @ weights)
    if np.any(weights):
        np.testing.assert_allclose(noise, 1., atol=1.e-9, rtol=0.)
    margin = ((q[:, None]-controls) @ weights)
    np.testing.assert_allclose(margin.min(), fit["lower_at_unit_noise"], atol=1.e-9, rtol=1.e-10)
    return dict(status=fit["status"], rank=len(t), ring_weights_per_dex=weights.tolist(),
                noise_variance=noise, model_distances=distance.tolist(),
                worst_linear_gap_lower=fit["lower_at_unit_noise"],
                worst_linear_gap_upper=fit["upper_at_unit_noise"],
                signed_linear_gaps=margin.tolist())


def ring_order(used, q, t, median, low, high):
    """Enclose log Q/halo on each retained ring, independent of score weights."""
    rows = []
    eps = 1.e-12
    for j,index in enumerate(np.flatnonzero(used)):
        if low[:,j].min() <= 0:
            rows.append(dict(ring_index=int(index), status="nonpositive_sample" if
                             median[:,j].min() <= 0 else "unresolved_positivity"))
            continue
        h = np.log10(median[:,j])
        imin, imax = int(h.argmax()), int(h.argmin())
        lo, hi = np.log10(low[:,j].min()), np.log10(high[:,j].max())
        comparisons = []
        for value in q[:,j]:
            lower, upper = float(value-hi), float(value-lo)
            if lower > eps:
                status = "qumond_above"
            elif upper < -eps:
                status = "qumond_below"
            elif value-h[imin] < -eps and value-h[imax] > eps:
                status = "reversal_sampled"
            else:
                status = "unresolved"
            comparisons.append(dict(status=status, gap_bounds_dex=[lower,upper],
                                    sampled_extrema_dex=[float(value-h[imin]),float(value-h[imax])]))
        rows.append(dict(ring_index=int(index), status="bounded",
                         sampled_extrema_removed_fraction=[float(t[imin]),float(t[imax])],
                         qumond_comparisons=comparisons))
    return rows


def partial_removal(cases,used,q,weights,steps=32):
    """Enclose the frozen score along a common linear force subtraction path."""
    results = {}
    t = np.linspace(0.,1.,steps+1)
    for key in CASES:
        case = cases[key]
        full = case["fields"]["halo"]
        kept = case["coarse_cdm"]["baryons_plus_finest_cdm"]
        if "inward_m_s2" not in full and "inward_m_s2" not in kept:
            results[key] = dict(status="missing_angles")
            continue
        def angles(field):
            g = np.asarray(field.get("inward_m_s2"),float)
            if g.shape!=(len(used),len(case["azimuths_rad"])) or not np.isfinite(g).all():
                raise ValueError("Invalid coarse subtraction samples")
            np.testing.assert_allclose(np.median(g,axis=1),field["median_m_s2"],rtol=1.e-12,atol=0)
            return g[used]
        a,b = angles(full),angles(kept)
        # Enclose each angular acceleration over each subinterval before
        # taking its median. Angular ranks may switch between endpoints.
        path = (1-t[:,None,None])*a+t[:,None,None]*b
        low = np.median(np.minimum(path[:-1],path[1:]),axis=2)
        high = np.median(np.maximum(path[:-1],path[1:]),axis=2)
        median = np.median(path,axis=2)
        rings = ring_order(used,q,t,median,low,high)
        if np.any(low<=0):
            results[key] = dict(status="nonpositive_sample" if np.any(median<=0)
                                else "unresolved_positivity",
                                ring_order=rings, affected_ring_indices=np.flatnonzero(used)[np.any(low<=0,axis=0)].tolist())
            continue
        reference = q[0]
        offsets = (q-reference)@weights
        terms = (reference-np.log10(median))@weights
        bound = np.minimum((reference-np.log10(low))*weights,
                           (reference-np.log10(high))*weights).sum(axis=1)
        j = int(np.argmin(terms))
        results[key] = dict(status="bounded",intervals=steps,ring_order=rings,
                            minimum_lower=(offsets+bound.min()).tolist(),
                            minimum_upper=(offsets+terms[j]).tolist(),
                            sampled_minimum_removed_fraction=float(t[j]),
                            endpoint_minimum=(offsets+min(terms[0],terms[-1])).tolist())
    return results


def coarse_sensitivity(report, used, q, controls, cov, operator, baseline):
    """Change only the halo force, keeping every selected ring and the original covariance."""
    cases = report["cases"]
    if not any("coarse_cdm" in cases[k] for k in CASES):
        return dict(status="unavailable")
    removed = []
    invalid = {}
    for k in CASES:
        if "coarse_cdm" not in cases[k]:
            raise ValueError("Incomplete coarse CDM sensitivity data")
        field = cases[k]["coarse_cdm"]["baryons_plus_finest_cdm"]
        g = np.asarray(field["median_m_s2"],float)
        if g.shape != used.shape or not np.isfinite(g).all():
            raise ValueError("Invalid force after coarse CDM removal")
        if np.any(g[used] <= 0):
            invalid[k] = np.flatnonzero(used & (g <= 0)).tolist()
        removed.append(g[used])
    if invalid:
        return dict(status="nonpositive_retained_force", invalid_ring_indices=invalid)
    if not len(operator):
        return dict(status="no_independent_contrasts")
    retained = np.log10(np.stack(removed))
    weights = np.asarray(baseline["ring_weights_per_dex"])
    gap = (q[:,None]-retained) @ weights
    frozen = min(baseline["worst_linear_gap_lower"],float(gap.min()))
    expanded = separation(operator,q,np.vstack((controls,retained)),cov)
    if (expanded["worst_linear_gap_upper"] < frozen-1.e-8 or
            expanded["worst_linear_gap_lower"] > baseline["worst_linear_gap_upper"]+1.e-8):
        raise ArithmeticError("Inconsistent coarse CDM sensitivity bounds")
    return dict(status="measured", retained_order=list(CASES),
                frozen_partial_removal=partial_removal(cases,used,q,weights),
                frozen_retained_gaps=gap.tolist(), frozen_joint_minimum=frozen,
                expanded_control_order=[*CASES,"native",*["without_coarse_"+k for k in CASES]],
                expanded=expanded)


def shape_partition(labels, chol, bends, q, controls, cov):
    """Remove one constant per tracer, then split the shape at fixed model pairs."""
    labels = np.asarray(labels)
    groups = list(dict.fromkeys(labels.tolist()))
    nuisance = np.column_stack([labels == key for key in groups]).astype(float)
    # After whitening, offsets span L^-1 N and bend rows span W L.
    axes = np.linalg.qr(np.linalg.solve(chol, nuisance), mode="reduced")[0]
    basis = np.column_stack((axes, (bends @ chol).T))
    np.testing.assert_allclose(basis.T @ basis, np.eye(basis.shape[1]), atol=1.e-9, rtol=0.)
    rest = np.linalg.qr(basis, mode="complete")[0][:, basis.shape[1]:]
    other = np.linalg.solve(chol.T, rest).T
    shape = np.vstack((bends, other))
    np.testing.assert_allclose(shape @ nuisance, 0., atol=1.e-10*np.linalg.norm(shape), rtol=0.)
    results = dict(tracer_order=groups, shape=separation(shape,q,controls,cov),
                   outside_bends=separation(other,q,controls,cov))
    gap = q[:,None]-controls
    def power(matrix):
        return np.sum((gap @ matrix.T)**2,axis=-1)
    bend2, other2 = power(bends), power(other)
    shape2 = bend2+other2
    offset2 = power(np.linalg.solve(chol.T, axes).T)
    total = power(np.linalg.solve(chol, np.eye(len(chol))))
    np.testing.assert_allclose(shape2+offset2,total,rtol=1.e-9,atol=1.e-16)
    np.testing.assert_allclose(shape2,np.square(results["shape"]["model_distances"]),rtol=1.e-9,atol=1.e-16)
    # Suppress ratios when a pure calibration shift leaves only roundoff.
    resolved = shape2 > 1.e-20*np.maximum(1.,total)
    fraction = np.divide(bend2,shape2,out=np.zeros_like(shape2),where=resolved)
    results["same_pair_squared"] = dict(offsets=offset2.tolist(),shape=shape2.tolist(),
                                        bends=bend2.tolist(),outside_bends=other2.tolist(),
                                        bend_share=np.where(resolved,fraction,None).tolist())
    return results, shape, other


def gravity_only(report):
    # Hide all kinematic series until force selection and weight fitting finish.
    gravity = {k:v for k,v in report.items() if k != "octants"}
    gravity["native"] = {k:v for k,v in report["native"].items() if k not in ("midplane_gas","octants")}
    return gravity


def projection_support(report, radius):
    """Verify the geometry independently of measured first-harmonic speeds."""
    from rar_zoom_beam import beam_coverage, slab_heights
    plan = report["projection_plan"]
    view = plan["view"]
    count = view.get("azimuths",64)
    if count != len(report["cases"]["base"]["azimuths_rad"]):
        raise ValueError("Projection azimuth count changed")
    coverage = dict(beam=beam_coverage(radius,view).tolist())
    if "heights_kpc" in view:
        heights = slab_heights(view["heights_kpc"])
        coverage["slab"] = beam_coverage(radius,view,heights).tolist()
    if coverage != plan["covered_indices"]:
        raise ValueError("Invalid planned beam coverage")
    if "octants" in report:
        if report["native"].get("octants",{}).get("view") != view:
            raise ValueError("Projection geometry changed")
        for case in CASES:
            projected = report["octants"][case]
            if ("slab" in projected) != ("slab" in coverage):
                raise ValueError("Projection slab changed")
            for stage,indices in coverage.items():
                row = projected[stage]
                first = row["first_harmonic"]
                if (row["cutoff_sigma"] != 5. or first["azimuth_count"] != 8
                        or first["covered_indices"] != indices
                        or ("all_angles" in first) != (count>8)
                        or (count>8 and (first["all_angles"]["covered_indices"] != indices
                                         or first["all_angles"]["azimuth_count"] != count))):
                    raise ValueError("Projection coverage changed")
    return radius[coverage.get("slab",coverage["beam"])]


def forecast(report, noise, tolerance_dex, *, pilot=None, force_lock=None):
    gravity = gravity_only(report)
    if force_lock is not None:
        if pilot is None or "octants" not in report:
            raise ValueError("Force replay requires a pilot and projected profiles")
    pairs = paired_features(gravity, tolerance_dex, pilot=pilot)
    radius = np.asarray(report["cases"]["base"]["radii_kpc"])
    if not np.array_equal(radius, noise["radii_kpc"]):
        raise ValueError("Covariance radii differ from the cutout")
    cov = np.asarray(noise["log10_acceleration_covariance_dex2"], float)
    if (cov.shape != (len(radius),)*2 or not np.isfinite(cov).all()
            or not np.allclose(cov, cov.T, rtol=1.e-12, atol=0.)):
        raise ValueError("Expected a finite symmetric ring covariance")
    eig = np.linalg.eigvalsh(cov)
    if eig[0] <= 1.e-12*eig[-1]:
        raise ValueError("Singular or ill-conditioned ring covariance")
    # No selection on model gap, sign stability or observed velocities.
    retained = [i for i, p in enumerate(pairs["pairs"])
                if p["native_support_certified"] and p["status"]=="measured"]
    if pilot is not None and "projection_plan" in report:
        covered = set(projection_support(report,radius))
        eligible = [i for i in retained if all(
            r in covered for side in ("inner_kpc","outer_kpc") for r in pairs["pairs"][i][side])]
        pairs["counts"]["outside_projection"] = len(retained)-len(eligible)
        retained = eligible
    rows = [pairs["pairs"][i] for i in retained]
    w = design(radius, rows)
    used = np.any(w != 0., axis=0)
    result = dict(radii_kpc=radius.tolist(), tolerance_dex=tolerance_dex,
                  counts=pairs["counts"], retained_pair_indices=retained,
                  qumond_order=list(CASES), control_order=[*CASES, "native"])
    if pilot is not None:
        result["pilot_selection"] = pairs["pilot_selection"]
        result["retained_pairs"] = [{k: row[k] for k in ("inner_kpc","outer_kpc","stride","tracer",
                                                          "minimum_baryon_speed_kms")} for row in rows]
    if not rows:
        if force_lock is not None:
            raise ValueError("No supported pairs for force replay")
        return dict(result, status="no_supported_pairs")
    # Restrict first so unselected nonpositive forces cannot enter a log
    # or receive numerical weight through the triangular solve.
    def profile(field):
        return np.log10(np.asarray(field["median_m_s2"])[used])

    fields = [report["cases"][key]["fields"] for key in CASES]
    q = np.stack([profile(f["qumond"]) for f in fields])
    controls = np.stack([profile(f["halo"]) for f in fields]+[profile(report["native"])])
    cov = cov[np.ix_(used, used)]
    w = w[:, used]
    for i, key in enumerate(CASES):
        for col, name in ((i, "halo"), (-1, "native")):
            direct = [p["contrasts"][key]["qumond_minus_control_dex"][name] for p in rows]
            np.testing.assert_allclose(w @ (q[i]-controls[col]), direct, atol=1.e-12, rtol=0.)
    chol = np.linalg.cholesky(cov)
    t = shape_coordinates(w, chol)
    # The balanced statistic cancels a common quadratic separately in each
    # pair, including the single-pair case where profiling loses all rank.
    balanced = design(radius, rows, balance=True)[:, used]
    u = shape_coordinates(balanced, chol)
    if len(u) > int(used.sum())-3:
        raise ArithmeticError("Balanced pairs exceed the quadratic-free rank")
    result["balanced_pairs"] = separation(u, q, controls, cov)
    result["balanced_coarse_cdm"] = coarse_sensitivity(
        report,used,q,controls,cov,u,result["balanced_pairs"])
    result["balanced_pairs"]["sigma_dex"] = np.linalg.norm(balanced @ chol,axis=1).tolist()
    result["balanced_pairs"]["paired_gaps_dex"] = {
        key: {name: (balanced @ (q[i]-controls[j])).tolist()
              for name,j in (("halo",i),("native",-1))}
        for i,key in enumerate(CASES)}
    if pilot is not None:
        # Compare the same radii and covariance before and after compression.
        identity = np.eye(len(chol))
        for label, operator in (("full",identity),("free_scale",np.diff(identity,axis=0))):
            result[label] = separation(shape_coordinates(operator,chol), q, controls, cov)
        labels = np.asarray(pilot["tracers"])[used]
        partition, shape, other = shape_partition(labels,chol,u,q,controls,cov)
        result["tracer_profile"] = partition
        tracer_shape, balanced_op = shape, u
        for name,op in (("shape",shape),("outside_bends",other)):
            partition[name+"_coarse_cdm"] = coarse_sensitivity(report,used,q,controls,cov,op,partition[name])
        for hi,lo in ((result["full"],result["free_scale"]),
                      (result["free_scale"],partition["shape"]),
                      (partition["shape"],result["balanced_pairs"]),
                      (partition["shape"],partition["outside_bends"])):
            if (np.any(np.array(lo["model_distances"]) > np.array(hi["model_distances"])+1.e-8)
                    or lo["worst_linear_gap_lower"] > hi["worst_linear_gap_upper"]+1.e-8):
                raise ArithmeticError("Inconsistent nested shape distances")
    full_rank = int(used.sum())-2
    if len(t) > full_rank:
        raise ArithmeticError("Pair rank exceeds the affine-free shape space")
    result.update(status="forecast", used_radii_kpc=radius[used].tolist(),
                  full_shape_rank_on_used_rings=full_rank,
                  spans_full_shape_on_used_rings=len(t)==full_rank,
                  paired=separation(t, q, controls, cov))
    # Unequal log-radius spans admit a smooth quadratic bend. Project its
    # response out once in whitened coordinates, allowing a free amplitude.
    x = np.log10(radius[used])
    shape = (x-x.mean())**2
    response = t @ shape
    if np.linalg.norm(response) > 1.e-11*np.linalg.norm(t)*np.linalg.norm(shape):
        u = np.linalg.svd(response[:, None], full_matrices=True)[0]
        t = u[:, 1:].T @ t
    result["free_quadratic"] = separation(t, q, controls, cov)
    if pilot is not None:
        # Reuse the fitted weights, including the exact floating point values.
        payload = json.dumps([gravity,noise,pilot,result],sort_keys=True,
                             separators=(",",":"),allow_nan=False).encode()
        result["force_sha256"] = hashlib.sha256(payload).hexdigest()
        if force_lock is not None and force_lock != result["force_sha256"]:
            raise ValueError("Force lock mismatch during replay")
        result["force_lock_verified"] = force_lock is not None
        result["projection_plan_verified"] = force_lock is not None and "projection_plan" in report
        if report.get("octants"):
            from rar_zoom_projected_shape import compare_views
            fits = dict(shape=partition["shape"], bends=result["balanced_pairs"],
                        outside_bends=partition["outside_bends"])
            partition["projection"] = compare_views(report,radius,used,q,controls,
                                                     tracer_shape,balanced_op,other,fits)
            if force_lock is not None and not partition["projection"]:
                raise ValueError("Missing projected profiles")
        elif force_lock is not None:
            raise ValueError("Missing projected profiles")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cutout", "noise", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--tolerance-dex", type=float, required=True)
    parser.add_argument("--pilot-tracers", type=Path)
    parser.add_argument("--force-lock", help="Required force_sha256 from an archived pilot forecast")
    parser.add_argument("--quadrature-check",type=Path,help="Nested projected cutout at fixed physical resolution")
    args = parser.parse_args()
    data = [p.read_bytes() for p in (args.cutout, args.noise)]
    plan = args.pilot_tracers.read_bytes() if args.pilot_tracers else None
    parsed = json.loads(plan) if plan is not None else None
    if plan is not None and not isinstance(parsed,dict):
        raise ValueError("Pilot plan must be a JSON object")
    result = forecast(*map(json.loads, data), args.tolerance_dex,
                      pilot=parsed,force_lock=args.force_lock)
    if plan is not None:
        result["pilot_sha256"] = hashlib.sha256(plan).hexdigest()
    result["input_sha256"] = {k: hashlib.sha256(b).hexdigest()
                              for k,b in zip(("cutout", "noise"), data)}
    if args.quadrature_check:
        from rar_zoom_quadrature import compare
        refined = args.quadrature_check.read_bytes()
        result["quadrature"] = compare(json.loads(data[0]),json.loads(refined),result)
        result["input_sha256"]["quadrature"] = hashlib.sha256(refined).hexdigest()
    payload = json.dumps(result, indent=2, allow_nan=False)
    with args.output.open("x") as stream:
        stream.write(payload+"\n")
