"""A common velocity contrast across independently varied photometric inputs."""
import numpy as np
from scipy.optimize import linprog

from ngc1744_beam_null import RADII, contrast_weights


def margin(q, halo, radial):
    """Maximise the worst gap for bounded additive errors per smoothed LOS sample."""
    q,halo,radial = (np.asarray(x,float) for x in (q,halo,radial))
    if (any(x.ndim!=2 or not np.isfinite(x).all() for x in (q,halo,radial))
            or min(len(q),len(halo))==0 or q.shape[1]!=halo.shape[1]
            or len(radial)!=q.shape[1]):
        raise ValueError("Invalid scenario vectors")
    if not len(radial):
        return dict(status="no_common_triplets")
    if np.linalg.matrix_rank(radial)!=len(radial):
        raise ValueError("Dependent triplets")
    # Each radial weight multiplies the sum of two opposite sector means.
    # z bounds its absolute value. 2 sum(z) <= 1 gives unit LOS response.
    n,r = radial.shape
    diff = (q[:,None]-halo).reshape(-1,n)
    scale = np.max(np.abs(diff)) or 1.
    a = np.zeros((2*r+1+len(diff),n+r+1))
    a[:r,:n],a[r:2*r,:n] = radial.T,-radial.T
    a[:r,n:-1] = a[r:2*r,n:-1] = -np.eye(r)
    a[2*r,n:-1] = 2.
    a[2*r+1:,:n],a[2*r+1:,-1] = -diff/scale,1.
    b = np.zeros(len(a))
    b[2*r] = 1.
    fit = linprog(np.r_[np.zeros(n+r),-1.],A_ub=a,b_ub=b,bounds=(None,None),
                  method="highs")
    if not fit.success:
        raise ValueError(fit.message)
    w = fit.x[:n]
    w = w/max(1.,2*np.linalg.norm(w@radial,1))
    lo,hi = float(min(q@w)),float(max(halo@w))
    gap = lo-hi
    # A convex combination of pair differences bounds their minimum.
    # Any ring vector mapping to that combination supplies an upper bound.
    mixture = np.maximum(0.,-fit.ineqlin.marginals[2*r+1:])
    mixture /= mixture.sum()
    y = fit.ineqlin.marginals[:r]-fit.ineqlin.marginals[r:2*r]
    y *= -scale
    y += np.linalg.lstsq(radial,mixture@diff-radial@y,rcond=None)[0]
    upper = float(np.max(np.abs(y))/2)
    tol = 1e-8*scale
    if not np.isfinite(upper) or upper+tol<gap:
        raise ValueError("Inconsistent margin bounds")
    result = dict(status="abstain",gap_lower_kms=max(0.,gap),gap_upper_kms=upper)
    if gap>tol:
        result.update(status="separated" if upper-gap<=tol else "positive_lower_bound",
                      triplet_weights=w.tolist(),ring_sum_weights=(w@radial).tolist(),
                      qumond_above_kms=(lo+hi)/2,strict_per_sample_limit_kms=gap/2,
                      limiting_q=int(np.argmin(q@w)),limiting_nfw=int(np.argmax(halo@w)))
    return result


def rotation_limit(fit, sides):
    """Same triplet multiplicities and fixed sector order for all scenarios."""
    sides = np.asarray(sides,float)
    if sides.ndim!=3 or sides.shape[2]!=2 or not len(sides) or not np.isfinite(sides).all():
        raise ValueError("Invalid rotation predictions")
    if not sides.shape[1]:
        return dict(status="no_common_triplets")
    means = sides.mean(axis=1)
    i,j = np.unravel_index(means.argmin(),means.shape)
    floor = float(means[i,j])
    result = dict(status="abstain",minimum_side_difference_kms=floor,
                  limiting_scenario=int(i),limiting_model=("qumond","nfw")[j])
    if floor>0 and "strict_per_sample_limit_kms" in fit:
        result.update(status="conditional",sign_limit_kms=floor/2,
                      joint_strict_limit_kms=min(floor/2,fit["strict_per_sample_limit_kms"]))
    return result


def oriented_score(report, los):
    """Apply a frozen sign rule and linear score to an in-memory LOS array."""
    from ngc1744_beam_null import ANGLE
    if report["rotation"]["status"]!="conditional":
        return None
    los = np.asarray(los,float)
    if los.shape!=(2,len(RADII),len(ANGLE)):
        raise ValueError("Wrong sector geometry")
    idx = np.searchsorted(RADII,report["triplets_kpc"])
    if not np.array_equal(RADII[idx],report["triplets_kpc"]):
        raise ValueError("Wrong radii")
    pair = los[:,idx]
    if not np.isfinite(pair).all():
        return None
    direction = np.sign(np.mean(pair[0]-pair[1]))
    if not direction:
        return None
    # Remove a common constant before computing sums to reduce cancellation.
    summed = ((pair[0]-pair.mean())+(pair[1]-pair.mean())).mean(axis=-1)
    frac = np.log(RADII[idx[:,1]]/RADII[idx[:,0]])/np.log(RADII[idx[:,2]]/RADII[idx[:,0]])
    bends = summed[:,1]-summed[:,0]-frac*(summed[:,2]-summed[:,0])
    return float(direction*(bends@report["triplet_weights"]))


MORPHS = ("resolved","circular")
FRAMES = ("raw","origin_subtracted")


def aperture(row):
    return tuple(float(row[k+"_kpc"]) for k in ("inner","middle","outer"))


def baryon_limits(rows, settings, cases):
    """Worst opposite-ray mismatch before any projected prediction is read."""
    scenarios = [name+"_"+case for name in settings for case in cases]
    if len(set(scenarios))!=24 or len(scenarios)!=24:
        raise ValueError("Expected 24 distinct photometric scenarios")
    indices,_ = contrast_weights(np.log10(RADII),2)
    limits = {m:np.zeros(len(indices)) for m in MORPHS}
    pending = {(s,m,f,tuple(RADII[idx])):i for s in scenarios for m in MORPHS
               for f in FRAMES for i,idx in enumerate(indices)}
    for row in rows:
        m = row["morphology"]
        key = (row["scenario"],m,row["frame"],aperture(row))
        if key not in pending:
            raise ValueError("Unexpected or duplicate ray aperture")
        i = pending.pop(key)
        raw = row["max_ray_mismatch_dex"]
        if raw=="":
            limits[m][i] = np.inf  # nonpositive baryon sample
        else:
            value = float(raw)
            if not np.isfinite(value) or value<0:
                raise ValueError("Invalid ray mismatch")
            limits[m][i] = max(limits[m][i],value)
    if pending:
        raise ValueError("Incomplete ray coverage")
    return limits


def forecast(tables, cases, limits=None, tolerance=None):
    indices,coeff = contrast_weights(np.log10(RADII),2)
    radial = np.zeros((len(indices),len(RADII)))
    radial[np.arange(len(indices))[:,None],indices] = coeff
    labels = [name+"/"+case for name in tables for case in cases]
    apertures = {tuple(RADII[idx]) for idx in indices}
    predictions = {}
    for name,rows in tables.items():
        for row in rows:
            key = (name+"/"+row["case"],row["morphology"],float(row["middle_kpc"]))
            if (key in predictions or aperture(row) not in apertures or row["control"]!="nfw" or float(row["sigma_kms"])!=0
                    or float(row["radial_kms"])!=0):
                raise ValueError("Unexpected sky scenario")
            predictions[key] = [float(row[m+k]) if row[m+k]!="" else np.nan
                                for k in ("_smoothed_los_kms","_side_difference_kms")
                                for m in ("qumond","control")]
    expected = {(label,m,r) for label in labels for m in ("resolved","circular") for r in RADII[indices[:,1]]}
    if set(predictions)!=expected:
        raise ValueError("Incomplete sky scenarios")
    result = dict(scenarios=labels,radii_kpc=RADII.tolist())
    if limits is not None:
        result.update(tolerance_dex=tolerance,required_frames=list(FRAMES))
    for morph in MORPHS:
        values = np.array([[predictions[label,morph,r] for r in RADII[indices[:,1]]] for label in labels])
        keep = np.isfinite(values).all(axis=(0,2))
        if limits is not None:
            matched = limits[morph]<=tolerance
            rejected = dict(
                n_matched=int(matched.sum()),
                invalid_baryons_kpc=RADII[indices[~np.isfinite(limits[morph])]].tolist(),
                above_tolerance_kpc=RADII[indices[~matched & np.isfinite(limits[morph])]].tolist(),
                matched_missing_los_kpc=RADII[indices[matched & ~keep]].tolist())
            keep &= matched
        q,h = values[:,keep,:2].transpose(2,0,1)
        result[morph] = dict(triplets_kpc=RADII[indices[keep]].tolist(),
                             cross_min_kms=(q.min(axis=0)-h.max(axis=0)).tolist(),
                             cross_max_kms=(q.max(axis=0)-h.min(axis=0)).tolist(),
                             **margin(q,h,radial[keep]))
        if limits is not None:
            result[morph].update(rejected,n_used=int(keep.sum()))
        result[morph]["rotation"] = rotation_limit(result[morph],values[:,keep,2:])
    return result


def empirical_control(tables, report, *, clipped=False):
    """Audit the scalar law with the existing QUMOND versus NFW weights frozen."""
    lookup = {(name+"/"+r["case"],r["morphology"],aperture(r)):r
              for name,rows in tables.items() for r in rows}
    result = {}
    for morph in MORPHS:
        fit = report[morph]
        if fit["rotation"]["status"]!="conditional":
            result[morph] = dict(status="no_oriented_score")
            continue
        w = np.asarray(fit["triplet_weights"])
        threshold = fit["qumond_above_kms"]
        rows = []
        for label in report["scenarios"]:
            selected = [lookup[label,morph,tuple(t)] for t in fit["triplets_kpc"]]
            def column(key):
                return np.array([float(r[key]) if r[key]!="" else np.nan for r in selected])

            prefix = "clipped_" if clipped else ""
            q = float(w@column(prefix+"qumond_smoothed_los_kms"))
            h = float(w@column(prefix+"control_smoothed_los_kms"))
            direct = float(w@column("empirical_direct_los_kms"))
            beam = float(w@column(prefix+"empirical_smoothed_los_kms"))
            sign = float(column(prefix+"empirical_side_difference_kms").mean())
            row = dict(scenario=label,qumond_kms=q if np.isfinite(q) else None,
                       nfw_kms=h if np.isfinite(h) else None,status="unavailable",
                       empirical_direct_kms=direct if np.isfinite(direct) else None)
            if np.isfinite([q,h,beam,sign]).all():
                row.update(empirical_smoothed_kms=beam,side_difference_kms=sign,
                           qumond_minus_empirical_kms=q-beam,empirical_minus_nfw_kms=beam-h)
                if np.isfinite(direct):
                    row["beam_shift_kms"] = beam-direct
                if sign:
                    score = float(np.sign(sign)*beam)
                    row.update(oriented_kms=score,status="above" if score>threshold else
                               "below" if score<threshold else "tie")
                else:
                    row["status"] = "ambiguous_rotation"
            rows.append(row)
        counts = {k:sum(row["status"]==k for row in rows)
                  for k in ("above","below","tie","unavailable","ambiguous_rotation")}
        result[morph] = dict(status="evaluated",threshold_kms=threshold,counts=counts,rows=rows)
    return result


def tracer_control(tables, report):
    """Test the original decision boundary after clipping without ring rescaling."""
    lookup = {(name+"/"+r["case"],r["morphology"],aperture(r)):r
              for name,rows in tables.items() for r in rows}
    result = {}
    for morph in MORPHS:
        fit = report[morph]
        if fit["rotation"]["status"]!="conditional":
            result[morph] = dict(status="no_oriented_score")
            continue
        w = np.asarray(fit["triplet_weights"])
        threshold = fit["qumond_above_kms"]
        rows = []
        for label in report["scenarios"]:
            selected = [lookup[label,morph,tuple(t)] for t in fit["triplets_kpc"]]
            for model,direction in (("qumond",1.),("control",-1.)):
                keys = (model+"_smoothed_los_kms","clipped_"+model+"_smoothed_los_kms",
                        "clipped_"+model+"_side_difference_kms")
                values = np.array([[float(r[k]) if r[k]!="" else np.nan for r in selected] for k in keys])
                row = dict(scenario=label,model="qumond" if direction>0 else "nfw",status="unavailable")
                rows.append(row)
                if not np.isfinite(values).all():
                    continue
                before,after = map(float,values[:2]@w)
                side = float(values[2].mean())
                row.update(shift_kms=after-before,side_difference_kms=side)
                if side<=0:
                    row["status"] = "rotation_not_preserved"
                    continue
                clearance = direction*(after-threshold)
                row.update(clearance_kms=clearance,status="preserved" if clearance>0 else "threshold_lost")
        complete = all(r["status"]=="preserved" for r in rows)
        summary = dict(status="preserved" if complete else "abstain",rows=rows)
        if complete:
            # Original LOS score has unit or smaller L1 norm. A side difference
            # can change by twice the uniform per-sample perturbation.
            summary["joint_strict_limit_kms"] = min(fit["rotation"]["joint_strict_limit_kms"],
                min(min(r["clearance_kms"],r["side_difference_kms"]/2) for r in rows))
        result[morph] = summary
    return result

def empirical_tracer(tables,report,nominal,tracer):
    """Test scalar-law ambiguity under both tracer choices at one frozen threshold."""
    alternative = empirical_control(tables,report,clipped=True)
    result = {}
    for morph in MORPHS:
        fit = report[morph]
        if fit["rotation"]["status"]!="conditional":
            result[morph] = dict(status="no_oriented_score")
            continue
        cut = fit["qumond_above_kms"]
        base,alt = nominal[morph],alternative[morph]
        if base["threshold_kms"]!=cut or alt["threshold_kms"]!=cut:
            raise ValueError("Changed empirical threshold")
        paired = []
        limits = []
        for label,a,b in zip(report["scenarios"],base["rows"],alt["rows"],strict=True):
            if a["scenario"]!=label or b["scenario"]!=label:
                raise ValueError("Mismatched empirical scenarios")
            row = dict(scenario=label,nominal=a["status"],clipped=b["status"])
            paired.append(row)
            if all("oriented_kms" in x for x in (a,b)):
                row["oriented_shift_kms"] = b["oriented_kms"]-a["oriented_kms"]
                row["opposite_classifications"] = {a["status"],b["status"]}=={"above","below"}
                for x in (a,b):
                    limits.append(min(cut-x["oriented_kms"],x["side_difference_kms"]/2))
        summary = dict(status="abstain",threshold_kms=cut,paired=paired,clipped_control=alt)
        if (paired and len(limits)==2*len(paired) and min(limits)>0
                and tracer[morph]["status"]=="preserved"):
            summary.update(status="separated_from_scalar_and_nominal_nfw",
                           joint_strict_limit_kms=min(min(limits),tracer[morph]["joint_strict_limit_kms"]))
        result[morph] = summary
    return result
