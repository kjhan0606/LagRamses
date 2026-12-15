"""Select linear combinations on the coarse mesh and transfer without changing weights or support."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import qr

from mhongoose_projection import INDEX,FILTER,RADII,write_csv
from mhongoose_odd import OBJECTS
from mhongoose_envelopes import FAMILIES,load
from ngc1744_sky_margin import margin


def operator():
    radial = np.zeros((2,9,13))
    radial[:,np.arange(9)[:,None],INDEX] = FILTER
    return radial.reshape(18,13)


def basis(q,h,keep):
    """Select independent rows of the radial operator without using a model gap."""
    radial = operator()[keep]
    if not len(radial):
        return [],0
    _,_,perm = qr(radial.T,pivoting=True,mode="economic")
    rank = np.linalg.matrix_rank(radial)
    subset = np.sort(perm[:rank])
    rows = radial[subset]
    transform = np.linalg.lstsq(rows.T,radial.T,rcond=None)[0]
    for data in (q[:,keep],h[:,keep]):
        np.testing.assert_allclose(data[:,subset]@transform,data,rtol=1.e-8,atol=1.e-9)
    return np.asarray(keep)[subset].tolist(),int(rank)


def fit_score(q,h,available,indices,cov):
    keep = [int(i) for i in indices if available[i%9] and np.isfinite(q[:,i]).all()
            and np.isfinite(h[:,i]).all()]
    subset,rank = basis(q,h,keep)
    details = dict(retained=keep,basis_indices=subset,rank=rank)
    if not keep:
        return dict(**details,status="no_common_triplets")
    radial = operator()[subset]
    decision = margin(q[:,subset],h[:,subset],radial)
    result = dict(**details,**decision)
    if "triplet_weights" in decision:
        w = np.asarray(decision["triplet_weights"])
        ring = w@radial
        if abs(ring.sum())>1.e-10 or 2*np.abs(ring).sum()>1.+1.e-9:
            raise ArithmeticError("Bad zero point or error normalization")
        sigma = np.sqrt(w@cov[np.ix_(subset,subset)]@w)
        if not sigma>0:
            raise ArithmeticError("Missing unit centroid response")
        result.update(sigma_per_unit_kms=float(sigma))
    return result


def replay(fit,q,h,available):
    if "triplet_weights" not in fit:
        return "no_separator",None
    keep = fit["retained"]
    if not (np.isfinite(q[:,keep]).all() and np.isfinite(h[:,keep]).all()
            and np.all(available[np.array(keep)%9])):
        return "missing",None
    idx,w = fit["basis_indices"],np.asarray(fit["triplet_weights"])
    cut = fit["qumond_above_kms"]
    safe = float(min((q[:,idx]@w).min()-cut,cut-(h[:,idx]@w).max()))
    return ("held" if safe>1.e-9 else "lost"),safe


def arrays(values,missing,ids,sl,controls,add_null,zeros):
    q = values[ids,sl,0,2].reshape(-1,18)
    control = values[ids,sl,:,2][:,:,controls].reshape(-1,18)
    omit = missing[ids,sl][:,:,controls].ravel()
    h = control[~omit]
    if add_null:
        h = np.vstack((h,zeros[ids].reshape(-1,18)))
    return q,h,int(omit.sum())

def analyze(data):
    groups,models,values,missing,support,cov,zeros = data
    family = {"nfw":FAMILIES["nominal"],"halo":FAMILIES["halo"],
              "joint":FAMILIES["halo"]+["empirical"]}
    for gal in OBJECTS:
        for origin in ("p3","kin","both"):
            def cases(mesh):
                return [i for i,g in enumerate(groups) if g["galaxy"]==gal and int(g["mesh"])==mesh
                        and origin in ("both",g["origin"])]
            training,validation = cases(256),cases(512)
            for i,j in zip(training,validation,strict=True):
                if any(groups[i][k]!=groups[j][k] for k in ("galaxy","origin","ml","map")):
                    raise ValueError("Unpaired grid test")
                np.testing.assert_allclose(cov[i],cov[j])
            for frame,sl in (("raw",slice(1)),("relative",slice(1,2)),("both",slice(2))):
                for name,names in family.items():
                    controls = [models.index(m) for m in names]
                    def rows(ids):
                        return arrays(values,missing,ids,sl,controls,name=="joint",zeros)
                    q,h,omitted = rows(training)
                    for tag,indices in (("step",range(9)),("bend",range(9,18)),("joint",range(18))):
                        fit = fit_score(q,h,support[training].all(axis=0),indices,cov[training[0]])
                        qt,ht,omitted_fine = rows(validation)
                        if omitted!=omitted_fine:
                            raise ValueError("Different calibration limits")
                        flag,safe = replay(fit,qt,ht,support[validation].all(axis=0))
                        if "triplet_weights" in fit:
                            _,baseline = replay(fit,q,h,support[training].all(axis=0))
                            np.testing.assert_allclose(2*baseline,fit["gap_lower_kms"],rtol=1e-9,atol=1.e-10)
                        yield dict(galaxy=gal,origin=origin,frame=frame,control=name,statistic=tag,
                                   cases=len(q),controls=len(h),uncalibrated=omitted,
                                   status=fit["status"],rank=fit["rank"],
                                   triplets=len({i%9 for i in fit["retained"]}),
                                   gap_kms=fit.get("gap_lower_kms"),upper_kms=fit.get("gap_upper_kms"),
                                   fine_status=flag,fine_margin_kms=safe,
                                   min_error_limit_kms=(min(fit["strict_per_sample_limit_kms"],safe)
                                                        if flag=="held" else None),
                                   unit_noise=fit.get("sigma_per_unit_kms")), fit


def run(root,out):
    out.mkdir()
    rows,fits = zip(*analyze(load(root)),strict=True)
    if len(rows)!=243:
        raise ValueError("Incomplete report")
    write_csv(out/"transfer.csv",rows)
    (out/"weights.json").write_text(json.dumps(
        [dict(**{k:r[k] for k in ("galaxy","origin","frame","control","statistic")},fit=f)
         for r,f in zip(rows,fits,strict=True)],allow_nan=False,indent=1)+"\n")


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
