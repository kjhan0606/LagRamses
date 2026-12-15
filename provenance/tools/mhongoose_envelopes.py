"""Model envelopes over fixed cases and centroid covariance in common beam units."""
import csv
from pathlib import Path
import sys

import numpy as np

from mhongoose_projection import INDEX, RADII, TAGS, write_csv
from mhongoose_odd import OBJECTS
from ngc1744_halo_transfer import OFFSETS

UNITS = ("intrinsic","pencil","beam")
FAMILIES = {"nominal":["nfw_0.00_0.00"],
            "halo":[f"{kind}_{a:.2f}_{b:.2f}" for kind in ("nfw","dc14") for a,b in OFFSETS],
            "empirical":["empirical"]}


def load(root):
    with (root/"cases.csv").open() as file:
        rows = list(csv.DictReader(file))
    with np.load(root/"contrasts.npz") as data:
        values,support,cov,null = [data[k] for k in ("predictions","coverage","unit_covariance","null")]
    models = ["qumond","empirical",*FAMILIES["halo"]]
    keys = [(i,f,m) for i in range(48) for f in ("raw","relative") for m in models]
    if len(rows)!=len(keys) or values.shape!=(len(rows),3,2,9):
        raise ValueError("Incomplete model outputs")
    pos = {(int(r["case"]),r["frame"],r["model"]):j for j,r in enumerate(rows)}
    if set(pos)!=set(keys):
        raise ValueError("Missing or repeated case")
    p = np.array([pos[key] for key in keys])
    groups = [rows[j] for j in p[::2*len(models)]]
    for key,j in zip(keys,p,strict=True):
        if any(groups[key[0]][k]!=rows[j][k] for k in ("origin","galaxy","ml","mesh","map")):
            raise ValueError("Different baryonic inputs in one case")
    shape = (48,2,len(models))
    missing = np.array([rows[j]["status"]=="outside_calibration" for j in p]).reshape(shape)
    values = values[p].reshape(*shape,3,2,9)
    if not np.isnan(values[missing]).all() or missing[:,:,:2].any():
        raise ValueError("Calibration mismatch")
    np.testing.assert_allclose(values[:,0,0,0],values[:,1,0,0],rtol=1e-10,atol=1e-23)
    return groups,models,values,missing,support,cov,null


def ranges(q,h):
    """Positive margin if all Q models lie on one side of all halo models."""
    before,after = q.min()-h.max(),h.min()-q.max()
    return float(max(before,after)),("Q_high" if before>=after else "Q_low")


def report(inputs):
    groups,models,values,missing,support,cov,null = inputs
    for galaxy in OBJECTS:
        for centre in ("p3","kin","both"):
            ids = [i for i,r in enumerate(groups) if r["galaxy"]==galaxy
                   and (centre=="both" or r["origin"]==centre)]
            if len(ids)!=(16 if centre=="both" else 8):
                raise ValueError("Incomplete galaxy")
            scale = np.sqrt(np.diag(cov[ids[0]])).reshape(2,9)
            np.testing.assert_allclose(cov[ids],np.broadcast_to(cov[ids[0]],cov[ids].shape))
            eligible = support[ids].all(axis=0)
            for frame,sl in (("raw",slice(1)),("relative",slice(1,2)),("both",slice(2))):
                for name,controls in FAMILIES.items():
                    model_ids = [models.index(m) for m in controls]
                    unavailable = missing[ids,sl][:,:,model_ids]
                    for j,obs in enumerate(UNITS):
                        if j==0 and name!="empirical" and frame!="both":
                            continue
                        f = values[ids,sl,: ,j]
                        for k,tag in enumerate(TAGS):
                            base = dict(galaxy=galaxy,centre=centre,frame=frame,
                                        control=name,observable=obs,statistic=tag)
                            for i,r in enumerate(RADII[INDEX[:,1]]):
                                a = f[:,:,0,k,i]
                                b = f[:,:,model_ids,k,i]
                                if not b.shape==unavailable.shape:
                                    raise ValueError("Broken control indexing")
                                q = np.broadcast_to(a[:,:,None],b.shape)[~unavailable]
                                h = b[~unavailable]
                                valid = bool(eligible[i] and len(h) and np.isfinite(a).all()
                                             and np.isfinite(h).all())
                                metric = dict(middle_arcsec=int(r),covered=bool(eligible[i]),
                                              uncalibrated=int(unavailable.sum()),
                                              q_missing=int(np.isnan(a).sum()),h_missing=int(np.isnan(h).sum()),
                                              valid=valid,paired_margin=None,margin=None,direction=None,
                                              lower_q=None,upper_q=None,lower_control=None,upper_control=None,
                                              unit_noise=None,half_gap_rms_kms=None,null_abs_kms=None)
                                if valid:
                                    margin,side = ranges(a,h)
                                    metric.update(paired_margin=max((q-h).min(),(h-q).min()),
                                                  margin=margin,direction=side,
                                                  lower_q=a.min(),upper_q=a.max(),
                                                  lower_control=h.min(),upper_control=h.max())
                                    if j==2:
                                        false = null[ids,k,i]
                                        metric.update(unit_noise=scale[k,i],
                                                      half_gap_rms_kms=max(0.,margin)/(2*scale[k,i]),
                                                      null_abs_kms=np.max(abs(false)))
                                yield dict(**base,**metric)

def summarize(rows):
    keys = ("galaxy","centre","frame","control","observable","statistic")
    blocks = {}
    for row in rows:
        blocks.setdefault(tuple(row[k] for k in keys),[]).append(row)
    for key,block in blocks.items():
        if len(block)!=9:
            raise ValueError("Missing radial comparison")
        good = [r for r in block if r["valid"]]
        best = max(good,key=lambda r:r["margin"],default=None)
        result = dict(zip(keys,key,strict=True))
        result.update(covered=sum(r["covered"] for r in block),valid=len(good),
                      paired=sum(r["paired_margin"]>0 for r in good),
                      separated=sum(r["margin"]>0 for r in good))
        for k in ("middle_arcsec","margin","direction","half_gap_rms_kms","null_abs_kms"):
            result["best_"+k] = best[k] if best else None
        yield result


if __name__=="__main__":
    root = Path(sys.argv[1])
    rows = list(report(load(root)))
    write_csv(root/"envelopes.csv",rows)
    write_csv(root/"summary.csv",list(summarize(rows)))
