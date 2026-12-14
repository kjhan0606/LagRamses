"""Transfer frozen angular and radial weights to matched zoom fields, without fitting."""
import numpy as np

from ngc1744_beam_null import RADII, contrast_weights
from ngc1744_sky_margin import MORPHS, oriented_score


def score(fit, tolerance, gbar, predictions, rows):
    """Require all chosen rays. Compare against the zoom's own QUMOND and CDM forces."""
    if fit["rotation"]["status"]!="conditional":
        return dict(status="no_oriented_score")
    ids,coeff = contrast_weights(np.log10(RADII),2)
    lookup = {tuple(RADII[idx]):i for i,idx in enumerate(ids)}
    selection = [lookup[tuple(t)] for t in fit["triplets_kpc"]]
    w = np.asarray(fit["triplet_weights"],float)
    if (not selection or len(set(selection))!=len(selection) or w.shape!=(len(selection),)
            or not np.isfinite(w).all()):
        raise ValueError("Invalid triplet selection")
    idx = ids[selection]
    radial = np.zeros(len(RADII))
    np.add.at(radial,idx,w[:,None]*coeff[selection])
    if not 0<2*np.linalg.norm(radial,1)<=1+1.e-10:
        raise ValueError("Invalid velocity error normalization")
    result = dict(triplets_kpc=fit["triplets_kpc"],triplet_weights=w.tolist())
    g = gbar[:,idx]
    if not np.all(np.isfinite(g)&(g>0)):
        return dict(result,status="unsupported_baryons")
    mismatch = float(np.max(abs(np.log10(g[0])-np.log10(g[1]))))
    result["center_subtracted_mismatch_dex"] = mismatch
    if mismatch>tolerance:
        return dict(result,status="unmatched_baryons")
    chosen = [rows[i] for i in selection]
    for row,t in zip(chosen,fit["triplets_kpc"],strict=True):
        if [row[k+"_kpc"] for k in ("inner","middle","outer")]!=list(t):
            raise ValueError("Contrast radii changed")
    series = {(name,mode):los for name,mode,los in predictions}
    for mode in ("direct","beam"):
        values = {}
        side_limits = []
        report = result[mode] = dict(status="missing_projection")
        for name in ("gas","circular","qumond","halo"):
            los = series[name,mode]
            if not np.isfinite(los[:,idx]).all():
                break
            # Axis points toward the prescribed receding side. Reject reversals
            # before attributing a linear score change to gas motions.
            side_limits.append(float((los[0,idx]-los[1,idx]).mean())/2)
            if side_limits[-1]<=0:
                report.update(status="rotation_not_preserved",model=name)
                break
            values[name] = oriented_score(fit,los)
        else:
            def part(key):
                return float(w @ [row["los_sum_kms"]["motion_"+mode][key] for row in chosen])
            motion = {key:part(key) for key in ("radial","vertical","azimuthal_excess")}
            gas,cold,q,h = [values[key] for key in ("gas","circular","qumond","halo")]
            if not np.isclose(sum(motion.values()),gas-cold,rtol=1.e-9,atol=1.e-9):
                raise ValueError("Motion terms do not close")
            def margin(s):
                return abs(s-h)-abs(s-q)
            m,n = margin(gas),margin(cold)
            # Each score changes by at most epsilon, including each model
            # prediction. The midpoint can therefore move by epsilon as well.
            midpoint = .5*(q+h)
            limit = min(*side_limits,abs(q-h)/2,abs(gas-midpoint)/2,abs(cold-midpoint)/2)
            report.update(status="measured",joint_strict_limit_kms=limit,scores_kms=values,motion_kms=motion,
                          gas_minus_circular_kms=gas-cold,circular_minus_cutout_halo_kms=cold-h,
                          qumond_minus_cutout_halo_kms=q-h,gas_margin_kms=m,circular_margin_kms=n,
                          closer_model_reverses=bool(m*n<0))
    return dict(result,status="matched_center_subtracted")


def transfer(reports,gbar,predictions,rows):
    if set(reports)!={"0.03","0.05"}:
        raise ValueError("Expected both matching tolerances")
    results = {}
    for key,report in reports.items():
        if float(key)!=report["tolerance_dex"] or report["radii_kpc"]!=RADII.tolist():
            raise ValueError("Unexpected bound or radius grid")
        results[key] = {m:score(report[m],float(key),gbar,predictions,rows) for m in MORPHS}
    return results
