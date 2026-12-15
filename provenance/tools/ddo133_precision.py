"""Ideal discrimination from DDO 133 ring speeds, respecting shared radii."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtri
from ddo52_fixed_field import M_PER_KPC

from ddo133_joint import (FAMILIES, GROUPS, STATS, MESHES, R, selection, load_fields,
                          predict, source_id, write_csv)


def transform(idx):
    """A maps log speed to bends. W maps correlated bends to orthogonal ring components."""
    active, inverse = np.unique(idx.ravel(), return_inverse=True)
    a = np.zeros((len(idx), len(active)))
    lo, mid, hi = idx.T
    f = np.log(R[mid]/R[lo])/np.log(R[hi]/R[lo])
    a[np.arange(len(idx))[:, None], inverse.reshape(idx.shape)] = np.column_stack((f-1, np.ones_like(f), -f))
    nuisance = np.column_stack((np.ones_like(active), np.log(R[active])))
    np.testing.assert_allclose(a@nuisance, 0., atol=1.e-14)
    left, s, vt = np.linalg.svd(a, full_matrices=False)
    rank = int((s > 1.e-11*s[0]).sum())
    w = left[:,:rank].T / s[:rank,None]
    np.testing.assert_allclose(w@a@a.T@w.T,np.eye(rank),atol=1.e-11)
    np.testing.assert_allclose(w@a,vt[:rank],atol=1.e-12)
    if rank == len(active)-2:
        q, _ = np.linalg.qr(nuisance)
        np.testing.assert_allclose(a.T@w.T@w@a,np.eye(len(active))-q@q.T,atol=1.e-11)
    return active,a,w


def least(q,h,pairs):
    diff = q[:,None,:]-h[None,:,:]
    norm = np.linalg.norm(diff,axis=-1)
    if not pairs.any() or pairs.shape!=norm.shape or not np.isfinite(norm).all():
        raise ValueError("Incomplete comparison")
    i,j = np.unravel_index(np.argmin(np.where(pairs,norm,np.inf)), norm.shape)
    return i,j,norm[i,j]


def precision(d):
    s = d/(2*ndtri(.9))
    return dict(s90_dex=s, upper_speed_percent=100*np.expm1(s*np.log(10.)))


def verify_choices(curves, table):
    if len(table)!=len(curves):
        raise ValueError("Missing model")
    for i, ((name,src,ds,dc),row) in enumerate(zip(curves,table,strict=True)):
        if (i,name,source_id(src),ds,dc) != tuple(row):
            raise ValueError("Mismatched choice identifiers")


def check_and_project(group, idx, vectors, curves):
    use,a,w = transform(idx)
    projected = {}
    speed = {}
    np.testing.assert_array_equal(vectors[group+"_indices"],idx)
    for mesh in MESHES:
        # Reconstruct each velocity curve, including the nonconstant radial factor.
        g = np.stack([model[mesh][0][:,use] for model in curves.values()])
        if np.min(g)<=0 or not np.isfinite(g).all():
            raise ValueError("Nonpositive ring summary")
        v = .5*np.log10(g*R[use]*M_PER_KPC/1.e6)
        delta = .5*vectors[group+"_"+mesh]
        np.testing.assert_allclose(v@a.T,delta,atol=1.e-13,rtol=1.e-10)
        projected[mesh] = delta@w.T
        speed[mesh] = v
    return use,w.shape[0],projected,speed


def distances(indices, src, projected, speed, stat, centre, profile):
    q,h = [np.array([i for i,m in enumerate(indices) if m[0]==name and centre in ("both",m[1][0])])
           for name in ("qumond",profile)]
    matches = np.array([[indices[i][1]==indices[j][1] for j in h] for i in q])
    for mode,allowed in (("matched",matches),("independent",np.ones_like(matches))):
        for mesh,table in projected.items():
            shaped = table[:,stat,:]
            i,j,d = least(shaped[q],shaped[h],allowed)
            iq,ih = q[i],h[j]
            def pair(a):
                return a[iq,stat]-a[ih,stat]
            raw = pair(speed[mesh])
            def shift(other):
                return np.linalg.norm(pair(projected[other])-pair(projected["base"]))
            yield dict(halo=profile, centre=centre, statistic=STATS[stat], order=mode,
                       mesh=mesh, q_id=iq, h_id=ih, q_choice=src[iq], h_choice=src[ih],
                       stellar_offset=indices[ih][2], concentration_offset=indices[ih][3],
                       d_dex=d, **precision(d), raw_l2_dex=np.linalg.norm(raw),
                       raw_max_dex=np.max(abs(raw)), pair_resolution_l2=shift("fine"),
                       pair_box_l2=shift("wide"))


def run(folder, array, joint, out):
    table = np.genfromtxt(joint/"models.csv", names=True, delimiter=",", dtype=None, encoding="utf-8")
    curves = predict(load_fields(folder,array))
    verify_choices(curves,table)
    names, sources = list(curves), table["source"]
    output, ranks = [], []
    with np.load(joint/"vectors.npz") as vectors:
        for group,cut in GROUPS.items():
            idx = selection(*cut)
            use, rank, arrays, speed = check_and_project(group,idx,vectors,curves)
            if rank != len(use)-2:
                raise ValueError("Check missing radial modes before interpreting as detrended speed")
            ranks.append(dict(group=group, distinct_rings=len(use), triplets=len(idx),
                              rank=rank, redundant=len(idx)-rank, nullity=len(use)-rank))
            for stat in range(len(STATS)):
                for centre in ("both","iorio","p3"):
                    for halo in FAMILIES:
                        output.extend(dict(group=group, **row) for row in
                                      distances(names,sources,arrays,speed,stat,centre,halo))
    if len(output)!=216:
        raise ValueError("Incomplete distance table")
    out.mkdir()
    write_csv(out/"rank.csv",ranks)
    write_csv(out/"precision.csv",output)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]),Path(sys.argv[4]))
