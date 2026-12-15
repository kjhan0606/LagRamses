"""Pool fixed map, centre and plane choices and audit the bend tables independently."""
from pathlib import Path
import sys
import numpy as np

from mhongoose_nfield import CASES, CONFIGS, MESHES, PLANES, ORIGINS, INDEX, RADII, RAYS, write_csv
from mhongoose_n5068 import read
from eso_pair_ml import lower_bound, interval


def bend(speeds):
    v = np.asarray(speeds)
    if v.shape!=(13,) or np.any(v<=0):
        raise ValueError("Missing rotation proxy")
    inner, mid, outer = INDEX.T
    f = np.log(RADII[mid]/RADII[inner])/np.log(RADII[outer]/RADII[inner])
    return 2*np.log10(v[mid]/(v[inner]**(1-f)*v[outer]**f))


def collect(dirs):
    data = {}
    for (plane,origin),root in zip(CASES,dirs,strict=True):
        curves = read(root/"curves.csv")
        bends = read(root/"bends.csv")
        with np.load(root/"fields.npz") as z:
            for mesh in MESHES:
                for cfg in CONFIGS:
                    def chosen(rows, frame):
                        match = [r for r in rows if (r["plane"],r["origin"],r["map"],int(r["mesh"]),r["frame"])
                                 == (plane,origin,cfg,mesh,frame)]
                        return match
                    prefix = f"{mesh}_{cfg}_"
                    gas,stars,ok,clean = [z[prefix+k] for k in ("gas","stars","paired","clean")]
                    if np.any(clean & ~ok):
                        raise ValueError("Inconsistent mask")
                    np.testing.assert_allclose(gas+stars,z[prefix+"g"][:,:,RAYS],rtol=1.e-9,atol=1.e-23)
                    for j,frame in enumerate(("raw","relative")):
                        c,b = chosen(curves,frame),chosen(bends,frame)
                        np.testing.assert_array_equal([int(r["radius_arcsec"]) for r in c],RADII)
                        np.testing.assert_array_equal([int(r["middle_arcsec"]) for r in b],RADII[2:-2])
                        for label,col in (("q","qumond_kms"),("h","nfw_kms")):
                            full = np.array([int(r[label+"_inward"])==64 for r in c])[INDEX].all(axis=1)
                            values = bend([float(r[col]) if r[col] else np.nan for r in c])
                            values[~full] = np.nan
                            check = [float(r[label+"_bend_dex"]) if r[label+"_bend_dex"] else np.nan for r in b]
                            np.testing.assert_allclose(values,check,equal_nan=True,atol=2.e-14,rtol=1.e-10)
                        data[plane,origin,mesh,cfg,frame] = (gas[j],stars[j],ok,clean,b)
    if len(data)!=48:
        raise ValueError("Missing field")
    return data


def envelopes(q,h):
    valid = np.isfinite(q) & np.isfinite(h)
    delta = q[valid]-h[valid]
    record = dict(valid=int(valid.sum()), low=None,high=None, direction=None, gap=None,
                  q_min=None,q_max=None,h_min=None,h_max=None)
    if valid.all():
        margin = max(q.min()-h.max(),h.min()-q.max())
        record.update(low=delta.min(),high=delta.max(),direction=(
            "above" if delta.min()>0 else "below" if delta.max()<0 else "mixed"),
            gap=margin,q_min=q.min(),q_max=q.max(),h_min=h.min(),h_max=h.max())
    return record
def aggregate(data):
    for plane in (*PLANES, "both"):
        for origin in (*ORIGINS, "all"):
            for mesh in (*MESHES,0):
                keys = [k for k in data if (plane in ("both",k[0]) and origin in ("all",k[1])
                                            and mesh in (0,k[2]))]
                g,s,ok,clean = [np.stack([data[k][i] for k in keys]) for i in range(4)]
                for ii,idx in enumerate(INDEX):
                    a, b = g[:,idx], s[:,idx]
                    m = a+b
                    raw = m.min()>0
                    bound = lower_bound(a,b,0.,1.)
                    has = interval(a,b,.05) is not None
                    mismatch = np.max(np.abs(np.log10(m[:,:,0]/m[:,:,1]))) if raw else None
                    def scores(label):
                        return np.array([float(data[k][4][ii][label] or "nan") for k in keys])
                    q,h = scores("q_bend_dex"),scores("h_bend_dex")
                    comparison = envelopes(q,h)
                    change = None
                    if not mesh and comparison["valid"] == len(keys):
                        pos = {k:i for i,k in enumerate(keys)}
                        alt = [pos[(p,o,512,c,f)] for p,o,n,c,f in keys if n==256]
                        low = [i for i,k in enumerate(keys) if k[2]==256]
                        change = np.max(np.abs((q-h)[alt]-(q-h)[low]))
                    optimistic = ok[:,idx].all()
                    masked = clean[:,idx].all()
                    passed = optimistic and raw and mismatch <= .03
                    if raw and bound is not None and bound>mismatch+1.e-10:
                        raise ArithmeticError("Lower bound exceeds the nominal mismatch")
                    if raw and mismatch<=.05 and not has:
                        raise ArithmeticError("Inconsistent mass sensitivity")
                    yield dict(plane=plane, origin=origin, mesh=mesh, middle_arcsec=int(RADII[idx[1]]),
                               samples=len(keys), covered=optimistic, clear=masked,
                               positive=raw, worst_dex=mismatch, pass_003=passed,
                               pass_005=optimistic and raw and mismatch<=.05,
                               lower_dex=bound, allowed_005=has,
                               grid_delta=change, **comparison)


def summarize(rows):
    for plane in (*PLANES,"both"):
        for origin in (*ORIGINS,"all"):
            for mesh in (*MESHES,0):
                sample = [r for r in rows if (r["plane"],r["origin"],r["mesh"])==(plane,origin,mesh)]
                if len(sample)!=9:
                    raise ValueError("Missing triplet")
                def count(k):
                    return sum(bool(r[k]) for r in sample)
                def best(k):
                    return min((r[k] for r in sample if r["covered"] and r[k] is not None),default=None)
                valid = [r for r in sample if r["valid"]==r["samples"]]
                robust = [r for r in valid if r["direction"]!="mixed"]
                apart = [r for r in robust if r["gap"]>0]
                yield dict(plane=plane, origin=origin, mesh=mesh, covered=count("covered"),
                           clear=count("clear"), positive=count("positive"), pass_003=count("pass_003"),
                           pass_005=count("pass_005"), best_mismatch=best("worst_dex"),
                           common_ml_bound=best("lower_dex"), allowed_005=count("allowed_005"),
                           complete=len(valid), same_sign=len(robust), disjoint=len(apart),
                           largest_gap=max((r["gap"] for r in apart),default=None))


def run(base, job, out):
    dirs = [base/f"mhongoose_nfield_{job}_{i}/products" for i in range(len(CASES))]
    rows = list(aggregate(collect(dirs)))
    summary = list(summarize(rows))
    if len(rows)!=324 or len(summary)!=36:
        raise ValueError("Incomplete output")
    out.mkdir()
    write_csv(out/"triplets.csv",rows)
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
