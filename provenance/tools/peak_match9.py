"""Compare periodic gas peaks with explicit ambiguity and translated controls."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from peak_z9_flow import N, read_mesh
from peak_z9_peaks import EPOCH, locate, masks

RADII = (2, 4, 8)
EARLY = 0.02000715729523397


def find_pairs(a, b, left, right, shift):
    # Shift all query points together. Query the fixed left tree in its
    # original frame to get the reciprocal distance and any second match.
    d, idx = right.query((a + shift) % N, k=2)
    j = idx[:, 0]
    e, back = left.query((b[j] - shift) % N, k=2)
    near = d[:, 0]
    mutual = (back[:, 0] == np.arange(len(a))) & (near < d[:, 1]) & (e[:, 0] < e[:, 1])
    assert np.array_equal(near[mutual], e[mutual, 0])
    # No competing centre within the same radius on either side.
    single = np.minimum(d[:, 1], e[:, 1])
    return j, near, mutual, single, near == d[:, 1]


def self_test():
    a = np.array([[255, 0, 0], [50, 0, 0], [60, 0, 0], [100, 0, 0], [108, 0, 0]])
    b = np.array([[1, 0, 0], [47, 0, 0], [53, 0, 0], [104, 0, 0]])
    left, right = [cKDTree(x, boxsize=N) for x in (a,b)]
    j, d, mutual, single, ties = find_pairs(a, b, left, right, np.zeros(3, int))
    assert mutual.tolist() == [True, False, False, False, False]
    assert d[0] == 2 and ties[1] and not ties[3] and j[0] == 0 and single[0] > 4
    for shift in ([2, 0, 0], [255, 254, 1], [3, 4, 5]):
        j, d, mutual, single, ties = find_pairs(a, b, left, right, np.array(shift))
        diff = (a[:, None] + shift - b + N//2) % N - N//2
        dist = np.linalg.norm(diff, axis=2)
        np.testing.assert_equal(d, dist.min(axis=1))
        for r in RADII:
            edges = dist <= r
            expected = (edges.sum(1) == 1) & (edges.sum(0)[j] == 1)
            np.testing.assert_equal(expected, (d <= r) & mutual & (single > r))


def checked(x):
    assert x.ndim == 2 and x.shape[1] == 3 and len(x) >= 2
    assert np.isfinite(x).all() and ((0 <= x) & (x < N) & (x == np.floor(x))).all()
    tree = cKDTree(x, boxsize=N)
    assert not tree.query_pairs(4, p=np.inf)
    return tree


def compare(name, a, b, active, other, shifts):
    left, right = checked(a), checked(b)
    j, d, mutual, single, ties = find_pairs(a, b, left, right, np.zeros(3, int))
    delta = (b[j] - a + N//2) % N - N//2
    np.testing.assert_equal(np.linalg.norm(delta, axis=1), d)
    assert len(set(j[mutual])) == mutual.sum()
    strict = (d <= 4) & mutual & (single > 4)
    with open(name + ".csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow("rank,x,y,z,nearest_rank,dx,dy,dz,d_cells,tied,mutual4,unique4,selected_left,selected_right".split(","))
        for i in range(len(a)):
            # Do not assign an arbitrary counterpart when two distances tie.
            match = [""] * 4 if ties[i] else [j[i]+1, *delta[i]]
            w.writerow([i+1, *a[i], *match, d[i], int(ties[i]), int(mutual[i] and d[i] <= 4),
                        int(strict[i]), int(active[i]), "" if ties[i] else int(other[j[i]])])

    def counts(j, d, mutual, single, ties):
        values = []
        for r in RADII:
            near = d <= r
            both = near & mutual
            unambiguous = both & (single > r)
            values.append([near.sum(), both.sum(), unambiguous.sum(),
                           (unambiguous & active).sum(), (unambiguous & active & other[j]).sum()])
        return values

    real = np.array(counts(j, d, mutual, single, ties))
    controls = np.array([counts(*find_pairs(a,b,left,right,s)) for s in shifts])
    result = dict(left=len(a), right=len(b), left_selected=int(active.sum()),
                  right_selected=int(other.sum()), radii={})
    labels = ["near", "reciprocal", "unique", "unique_left_selected", "unique_both_selected"]
    for i, radius in enumerate(RADII):
        table = result["radii"][radius] = {}
        for k, label in enumerate(labels):
            sample = controls[:, i, k]
            table[label] = dict(count=int(real[i,k]), mean_shifted=float(sample.mean()),
                                central_95_shifted=np.quantile(sample,[.025,.975]).tolist(),
                                shifts_at_least_as_large=int((sample >= real[i,k]).sum()))
    return result, strict, j, controls


def main(mode):
    self_test()
    rng = np.random.default_rng(20261221)
    shifts = np.column_stack(np.unravel_index(rng.choice(N**3-1,511,replace=False)+1,(N,)*3))
    with np.load("reference.npz") as f:
        p = f["q_xyz"]
        table = f["q_at_q"]
    flag = masks(table)["stable_core_three_axes"]
    assert len(p) == 56 and flag.sum() == 4 and list(p[1]) == [15,226,88]
    results = dict(mode=mode, shifts=len(shifts), primary_radius_cells=4,
                   scope="Eulerian peaks only. Shifts describe chance proximity, not galaxy identity.")
    archive = dict(shifts=shifts)

    def report(name, a, b, selected, counterpart):
        stats, strict, j, controls = compare(name,a,b,selected,counterpart,shifts)
        archive[name] = controls
        results[name] = stats
        return strict, j

    if mode == "early":
        pts, valid, indices = {}, {}, {}
        for key in ("q","l"):
            density, meta = read_mesh(key, EARLY)
            pts[key], values = locate(density[...,0])
            del density
            archive[key+"_xyz"] = pts[key]
            archive[key+"_density"] = values
            valid[key], indices[key] = report("z9q_z49"+key, p, pts[key], flag, np.zeros(len(values),bool))
        q, l = pts["q"], pts["l"]
        unique, idx = report("z49q_z49l",q,l,np.zeros(len(q),bool),np.zeros(len(l),bool))
        via_q = indices["q"]
        closed = valid["q"] & valid["l"] & unique[via_q] & (idx[via_q] == indices["l"])
        results["closed_ranks"] = (np.flatnonzero(closed)+1).tolist()
        results["selected_closed_ranks"] = (np.flatnonzero(closed & flag)+1).tolist()
    else:
        partner = {"pair":"l", "fine":"fine"}[mode]
        with np.load("catalogue.npz") as f:
            np.testing.assert_equal(p, f["q_xyz"])
            np.testing.assert_allclose(table, f["q_at_q"], atol=1.e-12, rtol=1.e-10)
            b = f[partner+"_xyz"]
            other = masks(f[partner+"_at_"+partner])["stable_core_three_axes"]
        strict, j = report("z9q_"+partner,p,b,flag,other)
        results["selected_ranks"] = (np.flatnonzero(strict & flag & other[j])+1).tolist()
        results["selected_pairs"] = [[int(i+1),int(j[i]+1)] for i in np.flatnonzero(strict & flag & other[j])]
    np.savez_compressed("controls.npz",**archive)
    print(json.dumps(results,indent=2,allow_nan=False))


if __name__ == "__main__":
    main(sys.argv[1])
