"""Stress a frozen LOS statistic under aperture registration changes."""
from statistics import NormalDist
import numpy as np

from ngc1744_beam_null import RADII, ANGLE, beam_weights, contrast_weights
from ngc1744_lopsided import basis, response
from ngc1744_noise import beam_covariance, propagate
from ngc1744_separation import decision


def move(targets, major=0., minor=0., pa=0., inc=0.):
    """Sky shifts in nominal major/minor arcsec, angle offsets in degrees."""
    x, y = targets[...,0], targets[...,1]*np.cos(np.deg2rad(62.+inc))
    a = np.deg2rad(pa)
    return np.stack((major+x*np.cos(a)-y*np.sin(a),
                     (minor+x*np.sin(a)+y*np.cos(a))/np.cos(np.deg2rad(62.))),axis=-1)


def frozen(q, c, matrix, noise, fit):
    threshold = fit["decision"]["qumond_above_kms"]
    d = decision(q,c,matrix,fit["weights"],noise,fit.get("amplitude_kms",0.))
    if d["status"] != "conditional":
        return d
    margin = min(d["qumond_min_kms"]-threshold,threshold-d["control_max_kms"])
    if margin <= 0:
        return dict(status="abstain",reason="threshold_crossed",margin_kms=margin)
    sd = max(d["projected_sd_at_unit_noise"].values())
    return dict(status="conditional", margin_kms=margin,
                max_pixel_sd_kms_for_5pct_error=margin/(NormalDist().inv_cdf(.95)*sd))


def orientation(valid, weights, points, covariances, fields):
    """Mean difference over geometrically complete rings, before seeing velocities."""
    complete = valid.reshape(2,len(RADII),len(ANGLE)).all(axis=(0,2))
    if not complete.any():
        raise ValueError("No complete ring for rotation sign")
    mask = np.repeat(complete,len(ANGLE)).astype(float)
    direction = np.r_[mask,-mask] / mask.sum()
    active = direction != 0
    means = {}
    for key,values in fields.items():
        # An unsupported velocity anywhere in a contributing beam invalidates the sign.
        projected = weights[active] @ values.T
        means[key] = direction[active] @ projected
    modes = (weights.T @ direction) @ basis(points).reshape(len(points),-1)
    loss = float(np.linalg.norm(modes.reshape(-1,2),axis=1).sum())
    variance = [float(direction @ cov @ direction) for cov in covariances.values()]
    if not variance or not np.isfinite(variance).all() or min(variance)<0:
        raise ValueError("Invalid rotation sign noise")
    return means,loss,float(np.sqrt(max(variance))),RADII[complete].tolist()


def joint_limit(sign, row, fit, verdict):
    """Union bound for a wrong sign or a wrong fixed-direction classification."""
    if verdict["status"] != "conditional":
        return dict(status="abstain",reason=verdict["reason"])
    means,loss,sd,rings = sign
    scores = np.concatenate([means[row["morphology"],m] for m in ("qumond",row["control"])])
    if not np.isfinite(scores).all():
        return dict(status="abstain",reason="unsupported_orientation")
    margin = float(scores.min() - fit.get("amplitude_kms",0.)*loss)
    if margin <= 0:
        return dict(status="abstain",reason="ambiguous_orientation",sign_margin_kms=margin)
    # The two statistics can be correlated. Reserve 2.5% for each one-sided tail.
    z = NormalDist().inv_cdf(.975)
    limit = verdict["max_pixel_sd_kms_for_5pct_error"]*NormalDist().inv_cdf(.95)/z
    return dict(status="conditional",sign_margin_kms=margin,sign_sd_at_unit_noise=sd,
                sign_radii_kpc=rings,sign_loss_per_kms=loss,
                max_pixel_sd_kms_for_5pct_error=min(limit,margin/(sd*z)) if sd else limit)


def stress(result, points, flux, targets, cov, beam, fields):
    """Hold the sky and dynamics fixed. Recompute sampling and both covariances."""
    fits = [(row,fit) for row in result["results"] if "weights" in row
            for fit in [row,*row["reoptimized"]] if fit["decision"]["status"]=="conditional"]
    if not fits:
        return
    triplets = np.asarray(result["triplets_kpc"])
    idx, w = contrast_weights(np.log10(RADII),2)
    keep = np.isin(RADII[idx[:,1]],triplets[:,1])
    np.testing.assert_array_equal(RADII[idx[keep]],triplets)
    for _,fit in fits:
        fit["sampling"] = {}
        fit["with_rotation_sign"] = {}
    cases = [("nominal",targets)] + [(f"{axis}_{sign:+d}",move(targets,**{axis:sign}))
                                    for axis in ("major","minor","pa","inc") for sign in (-1,1)]
    for name,positions in cases:
        weights,valid = beam_weights(points,flux,positions,cov)
        weights.eliminate_zeros()  # Zero-flux samples cannot invalidate a centroid.
        required = valid.reshape(2,len(RADII),len(ANGLE)).all(axis=(0,2))[idx[keep]]
        if not required.all():
            for _,fit in fits:
                fit["with_rotation_sign"][name] = dict(status="abstain",reason="missing_aperture")
                if name != "nominal":
                    fit["sampling"][name] = fit["with_rotation_sign"][name]
            continue
        noise = {}
        covariances = dict(independent=(weights@weights.T).toarray(),
                           beam=beam_covariance(points,beam,weights))
        sign_info = orientation(valid,weights,points,covariances,fields)
        if name == "nominal":
            for row,fit in fits:
                fit["with_rotation_sign"][name] = joint_limit(sign_info,row,fit,fit["decision"])
            continue
        for label,pixels in covariances.items():
            mom = propagate(np.zeros(len(valid)),valid,pixels)
            use = np.isin(mom["triplets_kpc"][:,1],triplets[:,1])
            np.testing.assert_array_equal(mom["triplets_kpc"][use],triplets)
            noise[label] = mom["los_cov"][np.ix_(use,use)]
        matrix = response(points,weights,triplets)
        curves = {}
        for key,values in fields.items():
            los = weights @ values.T
            summed = los.reshape(2,len(RADII),len(ANGLE),-1).sum(axis=0).mean(axis=1)
            curves[key] = np.einsum("ij,ijk->ki",w[keep],summed[idx[keep]])
        for row,fit in fits:
            q,c = [curves[row["morphology"],model] for model in ("qumond",row["control"])]
            if not np.isfinite(q).all() or not np.isfinite(c).all():
                verdict = dict(status="abstain",reason="unsupported_velocity")
            else:
                verdict = frozen(q,c,matrix,noise,fit)
            fit["sampling"][name] = verdict
            fit["with_rotation_sign"][name] = joint_limit(sign_info,row,fit,verdict)
    for _,fit in fits:
        signed = fit["with_rotation_sign"].values()
        fit["joint_max_pixel_sd_kms_for_5pct_error"] = (
            min(d["max_pixel_sd_kms_for_5pct_error"] for d in signed)
            if all(d["status"]=="conditional" for d in signed) else None)
        cases = [fit["decision"],*fit["sampling"].values()]
        fit["sampling_max_pixel_sd_kms_for_5pct_error"] = (
            min(d["max_pixel_sd_kms_for_5pct_error"] for d in cases)
            if all(d["status"]=="conditional" for d in cases) else None)
