"""DDO 154 nested angular sampling on a common, velocity-blind pixel mask."""
import numpy as np
from scipy.spatial import cKDTree

from ddo154_response import extract


def apertures(x,y,rings,pixel_area):
    """Nearest shared sky pixel within one equivalent pixel width, no gap filling."""
    if not np.isfinite(pixel_area) or pixel_area<=0:
        raise ValueError("Invalid pixel area")
    angle = 2*np.pi*np.arange(64)/64
    radius = np.arange(120,301,30)[:,None]
    targets = np.stack([radius*np.cos(angle),radius*np.sin(angle)*np.cos(np.radians(67.9))],axis=-1)
    distances,indices = cKDTree(np.column_stack([x,y])).query(targets)
    ok = (distances<=np.sqrt(pixel_area)) & (rings[indices]==np.arange(7)[:,None])
    if np.unique(indices[ok]).size!=ok.sum():
        raise ValueError("Repeated sky pixel in angular samples")
    return indices,ok,distances


def phase_average(out,w):
    """Separate the log transform from the change in angular fit weights."""
    phases = out["phases"]
    if len(phases)<2 or any(r["status"]!="measured" for r in phases+[out["union"]]):
        return dict(status="insufficient_coverage_or_rotation")
    speeds = np.array([p["observed_kms"] for p in phases])
    pooled = np.asarray(out["union"]["observed_kms"])
    if (speeds.shape!=(len(phases),7) or pooled.shape!=(7,) or not np.isfinite(speeds).all()
            or not np.isfinite(pooled).all() or np.any(speeds<=0) or np.any(pooled<=0)):
        raise ValueError("Invalid rotation speeds for angular averaging")
    mean = speeds.mean(axis=0)
    curvature = 2*np.log10(speeds/mean).mean(axis=0)
    weighting = 2*np.log10(mean/pooled)
    shift = np.mean([p["observed_bend_shift_dex"] for p in phases],axis=0)
    if np.any(curvature>1.e-13):
        raise ArithmeticError("Logarithmic mean exceeds arithmetic mean")
    np.testing.assert_allclose(w@(curvature+weighting),shift,atol=1.e-12,rtol=0.)
    return dict(status="measured",mean_phase_kms=mean.tolist(),log_mean_dex=curvature.tolist(),
                pooled_fit_dex=weighting.tolist(),log_mean_bends_dex=(w@curvature).tolist(),
                pooled_fit_bends_dex=(w@weighting).tolist(),mean_bend_shift_dex=shift.tolist())


def audit(selection,obs,rings,axis,mapping,reference,w):
    """Compare each interleaved octant phase with the union of complete phases."""
    indices,ok,distance = selection
    complete = [i for i in range(8) if ok[:,i::8].all()]
    out = dict(complete_phases=complete,missing_ring_angle_indices=np.argwhere(~ok).tolist(),
               angular_step_deg=360/64,valid_per_ring=ok.sum(axis=1).tolist(),
               max_accepted_offset_arcsec=float(distance[ok].max()) if ok.any() else None)
    if not complete:
        return dict(out,status="no_complete_phase")
    matrix = mapping[0]
    sense = reference["sense"]
    models = reference["models"]
    speeds = np.array([m["stream_kms"] for m in models])
    out["model_order"] = [{k:m[k] for k in ("box_kpc","mesh","model","pressure")} for m in models]

    # Keep the two archived bends separate. Their errors need not be independent.
    lookup = {(m["box_kpc"],m["mesh"],m["pressure"],m["model"]):i for i,m in enumerate(models)}
    if len(lookup)!=len(models):
        raise ValueError("Duplicate projected model")
    pairs = [(lookup[box,mesh,pressure,"qumond"],i)
             for (box,mesh,pressure,name),i in lookup.items() if name!="qumond"]
    out["qumond_halo_indices"] = pairs

    def fit(take):
        take = take.ravel()
        offset,coeff = extract(rings[take],axis[take],np.column_stack([obs[take],matrix[take]]))
        data = sense*coeff[:,0]
        predicted = coeff[:,1:]@speeds.T
        row = dict(systemic_kms=float(offset[0]),observed_kms=data.tolist(),
                   directions_per_ring=len(take)//7)
        if np.any(data<=0) or np.any(predicted<=0):
            return dict(row,status="inconsistent_rotation")
        residual = (w@(2*np.log10(data[:,None]/predicted))).T
        differences = [abs(residual[h])-abs(residual[q]) for q,h in pairs]
        return dict(row,status="measured",bend_residual_dex=residual.tolist(),
                    abs_halo_minus_abs_qumond_dex=np.asarray(differences).tolist())

    dense = fit(indices[:,np.isin(np.arange(64)%8,complete)])
    out.update(union=dense,phases=[],status="partial_coverage" if len(complete)<8 else "complete")
    for phase in complete:
        row = fit(indices[:,phase::8])
        row["phase_index"] = phase
        if len(complete)>1 and dense["status"]==row["status"]=="measured":
            delta = 2*np.log10(np.array(row["observed_kms"])/dense["observed_kms"])
            row["observed_bend_shift_dex"] = (w@delta).tolist()
            a,b = (np.asarray(v["bend_residual_dex"]) for v in (row,dense))
            row["residual_shift_dex"] = (a-b).tolist()
            row["residual_sign_reversal"] = ((a*b<0)&(np.minimum(abs(a),abs(b))>1.e-13)).tolist()
            p,q = (np.asarray(v["abs_halo_minus_abs_qumond_dex"]) for v in (row,dense))
            row["absolute_residual_order_reversal"] = (
                (p*q<0)&(np.minimum(abs(p),abs(q))>1.e-13)).tolist()
        out["phases"].append(row)
    out["phase_average"] = phase_average(out,w)
    return out


def common_bias(w,residuals,prefer):
    """Smallest common fractional ring bias giving weak preference on both bends."""
    from scipy.optimize import linprog

    w = np.asarray(w,float)
    values = np.asarray(residuals,float)
    if (prefer not in ("qumond","halo") or values.ndim!=3 or values.shape[1:]!=(2,2)
            or not len(values) or w.shape!=(2,7) or not np.isfinite(values).all()
            or not np.isfinite(w).all() or np.linalg.matrix_rank(w)!=2):
        raise ValueError("Invalid shared angular comparison")
    np.testing.assert_allclose(w.sum(axis=1),0.,atol=1.e-12)
    q,h = values[:,0],values[:,1]
    # Observed minus predicted. A log-acceleration perturbation t adds to both.
    # (h+t)^2 - (q+t)^2 = 2(h-q)(t + (h+q)/2).
    direction = (h-q)*(1 if prefer=="qumond" else -1)
    midpoint = -(h+q)/2
    lower = np.max(np.where(direction>1.e-13,midpoint,-np.inf),axis=0)
    upper = np.min(np.where(direction< -1.e-13,midpoint,np.inf),axis=0)
    def finite(a):
        return [float(v) if np.isfinite(v) else None for v in a]
    out = dict(lower_dex=finite(lower),upper_dex=finite(upper),
               unresolved_model_gaps_by_bend=(abs(direction)<=1.e-13).sum(axis=0).tolist())
    if not np.any(abs(direction)>1.e-13):
        return dict(out,status="indistinguishable_predictions",fraction=0.,ring_fraction=[0.]*7)
    if np.any(lower>upper):
        return dict(out,status="conflicting_bounds",conflict_dex=np.maximum(lower-upper,0.).tolist())
    # Full row rank makes a nonempty rectangle reachable. W removes the
    # common log midpoint of [1-f,1+f], leaving half-width 2 atanh(f)/ln(10).
    rhs = np.r_[lower,-upper]
    keep = np.isfinite(rhs)
    a,b = np.vstack([w,-w])[keep],rhs[keep]
    if np.all(b<=0):
        return dict(out,status="already_weakly_preferred",fraction=0.,ring_fraction=[0.]*7)
    scale = b.max()
    constraints = np.vstack([np.eye(7),-np.eye(7)])
    fit = linprog(np.r_[np.zeros(7),1.],
                  A_ub=np.vstack([np.c_[-a,np.zeros(len(b))],np.c_[constraints,-np.ones(14)]]),
                  b_ub=np.r_[-b/scale,np.zeros(14)],bounds=[(None,None)]*7+[(0,None)],
                  method="highs",options={"primal_feasibility_tolerance":1.e-10,
                                          "dual_feasibility_tolerance":1.e-10})
    if not fit.success:
        raise ValueError(fit.message)
    x = fit.x[:-1]
    dual = np.maximum(0.,-fit.ineqlin.marginals[:len(b)])
    dual /= max(1.,abs(dual@a).sum())
    width = max(abs(x))
    if max(b/scale-a@x)>1.e-8 or abs(width-dual@(b/scale))>1.e-8:
        raise ArithmeticError("Unverified common angular bias")
    fraction = np.tanh(np.log(10)*scale*width/2)
    if fraction>=1:
        raise ArithmeticError("Unrepresentable velocity correction")
    shift = np.expm1(.5*(np.log(10)*x*scale+np.log1p(-fraction**2)))
    if max(abs(shift))>fraction+1.e-11 or max(b-a@(2*np.log10(1+shift)))>1.e-10:
        raise ArithmeticError("Invalid reconstructed ring correction")
    return dict(out,status="requires_bias",fraction=float(fraction),ring_fraction=shift.tolist())


def shared_comparison(rows,w,files):
    """Envelope over correlated reductions. Each physical choice stays separate."""
    from itertools import product
    from ddo154_projection_check import ANCHORS,GRIDS

    keys = [(r["file"],r["height_kpc"],r["pixel_arcsec"]) for r in rows]
    if len(keys)!=8 or set(keys)!=set(product(files,(.2,.65),(1.5,.75))):
        raise ValueError("Incomplete sky reductions")
    phases = rows[0]["angular"]["complete_phases"]
    output = []
    for height,anchor,pressure in product((.2,.65),ANCHORS,(False,True)):
        full,pooled = [],[]
        for row in rows:
            if row["height_kpc"]!=height:
                continue
            obs,angular = row["response"],row["angular"]
            if angular["complete_phases"]!=phases:
                raise ValueError("Angular selection changed")
            models = obs["models"]
            lookup = {(m["box_kpc"],m["mesh"],m["pressure"],m["model"]):i for i,m in enumerate(models)}
            if len(lookup)!=24 or len(models)!=24:
                raise ValueError("Invalid angular model family")
            if phases:
                order = [{k:m[k] for k in ("box_kpc","mesh","model","pressure")} for m in models]
                if (angular["model_order"]!=order or
                        [p["phase_index"] for p in angular["phases"]]!=phases):
                    raise ValueError("Angular response order changed")
            for box,mesh in GRIDS:
                pair = [lookup[box,mesh,pressure,name] for name in ("qumond",anchor)]
                full.append([models[j]["bend_residual_dex"] for j in pair])
                if phases:
                    for fit in [angular["union"],*angular["phases"]]:
                        if fit["status"]=="measured":
                            pooled.append([fit["bend_residual_dex"][j] for j in pair])
        def evaluate(values):
            return {name:common_bias(w,values,name) for name in ("qumond","halo")}
        entry = dict(height_kpc=height,anchor=anchor,pressure=pressure,all_pixels=evaluate(full))
        if len(phases)<2 or len(pooled)!=len(full)*(1+len(phases)):
            entry["including_angular_samples"] = dict(status="insufficient_coverage_or_rotation")
        else:
            entry["including_angular_samples"] = evaluate(full+pooled)
        output.append(entry)
    return output
