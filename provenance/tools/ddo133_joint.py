"""Joint bend distances for the 20 inner and four outer DDO 133 triplets."""
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np

from ddo133_field import R, RADII, CASES, GASES, LIGHTS, MESHES, write_csv
from ddo52_fixed_field import halo_parameters, dm_v2, dc14_dm_v2, M_PER_KPC
from ngc1744_halo_transfer import OFFSETS

GROUPS = {"broad": (1., 33.), "outer": (1.85, 22.)}
STATS = ("mean", "median_raw", "median_relative")
FAMILIES = ("nfw", "dc14")


def selection(rmin, spacing):
    return np.array([idx for idx in combinations(range(len(R)), 3)
                     if R[idx[0]]>rmin and min(np.diff(RADII[list(idx)]))>=spacing], dtype=int).reshape(-1, 3)


def bends(indices, accel):
    """Signed middle log acceleration minus the log-radius interpolant."""
    if not np.all(np.isfinite(accel)) or (accel[..., indices] <= 0).any():
        raise ValueError("Invalid ring acceleration")
    lo, mid, hi = indices.T
    t = np.log(R[mid]/R[lo])/np.log(R[hi]/R[lo])
    y = np.log10(accel[..., indices])
    return y[..., 1] - y[..., 0] - t*(y[..., 2]-y[..., 0])


def label(idx):
    return "_".join(str(int(v)) for v in RADII[idx])


def summaries(field):
    if field.shape != (2,15,64) or not np.isfinite(field).all():
        raise ValueError("Expected both frames on every ring")
    means = field.mean(axis=-1)
    np.testing.assert_allclose(means[0], means[1], atol=1.e-24, rtol=1.e-11)
    return np.vstack([means[0], np.median(field, axis=-1)]), (field <= 0).sum(axis=-1)


def closest(q, h, permitted):
    """Require the same pair at all coordinates. Also return the pointwise optimistic limit."""
    if (q.ndim!=2 or h.ndim!=2 or q.shape[1]!=h.shape[1] or not np.isfinite(q).all()
            or not np.isfinite(h).all() or permitted.shape!=(len(q),len(h)) or not permitted.any()):
        raise ValueError("Invalid bend comparison")
    dq = q[:,None,:]-h[None,:,:]
    dist = np.where(permitted[:,:,None],np.abs(dq),np.inf)
    norm = np.max(dist, axis=-1)
    i, j = np.unravel_index(norm.argmin(), norm.shape)
    k = int(dist[i,j].argmax())
    point = np.min(dist,axis=(0,1))
    if np.max(point) > norm[i,j]+1.e-14:
        raise AssertionError("Inconsistent distance ordering")
    return i,j,k,dq[i,j],point


def family(name, stellar, ds, dc):
    args = halo_parameters(stellar,ds,dc)
    if name=="nfw":
        v2 = dm_v2(R,*args)
    elif name=="dc14":
        # The shared implementation rejects a mass ratio outside its calibrated interval.
        v2,_ = dc14_dm_v2(R,stellar,*args)
    else:
        raise ValueError(name)
    return v2*1.e6/(R*M_PER_KPC)


def source_id(p):
    return "_".join(map(str,p))


def load_fields(folder, job):
    data = {}
    for task,(origin,pa) in enumerate(CASES):
        base = folder/f"ddo133_field_{job}_{task}"/"products"
        params = np.genfromtxt(base/"parameters.csv", names=True, delimiter=",", dtype=None, encoding="utf-8")
        with np.load(base/"fields.npz") as z:
            for light,gas in product(LIGHTS,GASES):
                if not z[gas+"_pairs"].all():
                    raise ValueError("Incomplete map coverage")
                maps = (origin,pa,light,gas)
                cases = {}
                for mesh in MESHES:
                    row, = [r for r in params if (r["mesh"], r["light"],r["gas"])==(mesh,light,gas)]
                    if (row["origin"],row["pa_deg"])!=(origin,pa):
                        raise ValueError("Incorrect task order")
                    prefix = f"{light}_{gas}_{mesh}_"
                    q,g = (z[prefix+name][:,0] for name in ("q","g"))
                    cases[mesh] = (q,g,row["stellar_msun"])
                data[maps] = cases
    if len(data)!=16:
        raise ValueError("Incomplete source set")
    return data


def predict(fields):
    curves = {}
    for maps, values in fields.items():
        for mesh,(q,g,mass) in values.items():
            curves.setdefault(("qumond",maps,0.,0.),{})[mesh] = summaries(q)
            for label, (ds,dc) in product(FAMILIES,OFFSETS):
                extra = family(label,mass,ds,dc)
                curves.setdefault((label,maps,ds,dc),{})[mesh] = summaries(g+extra[None,:,None])
    if len(curves)!=304:
        raise ValueError("Missing halo case")
    return curves


def triplet_diagnostics(q, h, paired, indices, key):
    dv = (q[:,None,:]-h[None,:,:])[paired]
    for j,index in enumerate(indices):
        a,b = q[:,j],h[:,j]
        yield dict(**key, radii=label(index), q_min=a.min(), q_max=a.max(),
                   h_min=b.min(), h_max=b.max(), paired_min=dv[:,j].min(),
                   paired_max=dv[:,j].max(), gap=max(a.min()-b.max(), b.min()-a.max()))


def analyze(curves, group, stat, centre, halo, strict=False):
    idx = selection(*GROUPS[group])
    used = np.unique(idx)
    where = STATS.index(stat)
    key = dict(group=group, statistic=stat, centre=centre, halo=halo, inward_only=strict)
    def eligible(name):
        if name[0] not in ("qumond",halo) or centre not in ("both",name[1][0]):
            return False
        return not strict or all(np.all(counts[:,used]==0) for a,counts in curves[name].values())
    qall = [m for m in curves if m[0]=="qumond" and eligible(m)]
    hall = [m for m in curves if m[0]==halo and eligible(m)]
    if not qall or not hall:
        return [], []
    paired = np.array([[q[1]==h[1] for h in hall] for q in qall])
    def vector(models,mesh):
        return bends(idx,np.stack([curves[name][mesh][0][where] for name in models]))
    qv,hv = [{mesh:vector(models,mesh) for mesh in MESHES} for models in (qall,hall)]
    grid = {}
    for ref,alt,tag in (("base","fine","resolution"),("base","wide","box")):
        for name, array in (("q",qv),("h",hv)):
            grid[name+"_"+tag] = np.max(np.abs(array[ref]-array[alt]))
    summaries_out, diagnostics = [], []
    for mesh in MESHES:
        q,h = qv[mesh],hv[mesh]
        if paired.any() and not strict:
            diagnostics.extend(triplet_diagnostics(q,h,paired,idx,dict(**key,mesh=mesh)))
        for ordering in ("matched","independent"):
            eligible_pairs = paired if ordering=="matched" else np.ones_like(paired)
            if not eligible_pairs.any():
                continue
            i,j,k,delta,point = closest(q,h,eligible_pairs)
            qm,hm = qall[i],hall[j]
            def adverse(m):
                return np.max(curves[m][mesh][1][:,used])
            def changes(ref,alt):
                return np.abs((qv[ref][i]-hv[ref][j])-(qv[alt][i]-hv[alt][j])).max()
            row = dict(**key, mesh=mesh, order=ordering, n_q=len(qall), n_h=len(hall),
                       allowed_pairs=int(eligible_pairs.sum()), joint_dex=abs(delta[k]),
                       pointwise_dex=point.max(), largest_at=label(idx[k]),
                       q_choice=source_id(qm[1]), h_choice=source_id(hm[1]),
                       stellar_offset=hm[2], concentration_offset=hm[3],
                       q_at_peak=q[i,k], h_at_peak=h[j,k], difference=delta[k],
                       q_max_nonpositive=adverse(qm), h_max_nonpositive=adverse(hm),
                       pair_resolution=changes("base","fine"), pair_box=changes("base","wide"), **grid)
            summaries_out.append(row)
    return summaries_out, diagnostics


def run(folder, job, out):
    fields = load_fields(folder, job)
    curves = predict(fields)
    results, diagnostics, support = [], [], []
    if [len(selection(*x)) for x in GROUPS.values()] != [20,4] or len(selection(1.85,33.)):
        raise ValueError("Unexpected ring spacing")
    for group,stat,centre,halo,strict in product(GROUPS,STATS,("both","iorio","p3"),FAMILIES,(False,True)):
        rows, details = analyze(curves,group,stat,centre,halo,strict)
        if not strict and len(rows)!=6:
            raise ValueError("Missing joint comparisons")
        results.extend(rows)
        diagnostics.extend(details)
    saved = {}
    for group, cuts in GROUPS.items():
        indices = selection(*cuts)
        used = np.unique(indices)
        saved[group+"_indices"] = indices
        for mesh in MESHES:
            vals = np.stack([c[mesh][0] for c in curves.values()])
            saved[group+"_"+mesh] = bends(indices,vals)
        for model in ("qumond",*FAMILIES):
            chosen = [c for name,c in curves.items() if name[0]==model]
            def value(m,stat):
                return saved[group+"_"+m][[name[0]==model for name in curves],STATS.index(stat)]
            for m in MESHES:
                flagged = np.stack([c[m][1][:,used] for c in chosen])
                support.append(dict(group=group, halo=model, mesh=m, cases=len(chosen),
                                    positive_raw=(flagged[:,0].max(axis=1)==0).sum(),
                                    positive_relative=(flagged[:,1].max(axis=1)==0).sum(),
                                    positive_both=(flagged.max(axis=(1,2))==0).sum(),
                                    max_outward=flagged.max(),
                                    max_frame_change_dex=np.abs(value(m,"median_raw")-
                                                                value(m,"median_relative")).max()))
    out.mkdir()
    write_csv(out/"summary.csv",results)
    write_csv(out/"ranges.csv",diagnostics)
    write_csv(out/"support.csv",support)
    write_csv(out/"models.csv",[dict(id=i,model=n,source=source_id(p),stellar_offset=a,
                                    concentration_offset=b) for i,(n,p,a,b) in enumerate(curves)])
    np.savez_compressed(out/"vectors.npz",**saved)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
