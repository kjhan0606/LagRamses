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
    return out
