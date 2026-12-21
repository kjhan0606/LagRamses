"""Compare the signed acceleration and convergence of the matched parent regions."""
import csv
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree


def read(root):
    return json.loads((root / "summary.json").read_text())


def write(name, rows):
    with open(name+".csv", "x") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def contributions(x):
    # Share each interaction equally among the inputs involved.
    v, a, b, ab, c, ac, bc, abc = x[:, :8].T
    f, g, h = ab-a-b+v, ac-a-c+v, bc-b-c+v
    joint = (abc-ab-ac-bc+a+b+c-v)/3
    return np.column_stack((a-v+(f+g)/2+joint, b-v+(f+h)/2+joint, c-v+(g+h)/2+joint))


def signs(x):
    # Each gas is tested against the identical dark acceleration.
    nl, nq, ll, ql, lq, qq = x[:, 8:14].T
    dark = ll - nl
    np.testing.assert_allclose(dark, ql-nq, atol=1.e-11, rtol=1.e-11)
    first, last = lq-ll, qq-ql
    opposite = first*last < 0
    np.testing.assert_array_equal(opposite, ((lq-nl)-dark)*((qq-nq)-dark) < 0)
    gas = (nl > 0) & (nq > 0)
    inward = (x[:, 8:14] > 0).all(axis=1)
    return opposite, gas, inward


def terms(epoch, root):
    with (root / "positions.tsv").open() as f:
        categories = np.array([row["group"] for row in csv.DictReader(f, delimiter="\t")])
    with (root / "groups.csv").open() as f:
        rows = list(csv.DictReader(f))
    out = []
    with np.load(root / "states.npz", allow_pickle=False) as archive:
        for r in (2, 4):
            x = archive[f"r{r}"]
            assert x.shape == (21918, 16) and np.isfinite(x).all()
            opposite, gas, inward = signs(x)
            match = gas & (np.maximum(x[:,8], x[:,9]) <= np.minimum(x[:,8], x[:,9])*10**.03)
            np.testing.assert_array_equal(match, archive[f"match{r}"])
            for row in rows:
                if int(row["radius"]) != r:
                    continue
                use = categories == row["group"]
                if int(row["matched"]):
                    use &= match
                assert use.sum() == int(row["n"])
                if not use.any():
                    continue
                y = x[use]
                diff = y[:,7]-y[:,0]
                c = contributions(y)
                np.testing.assert_allclose(c.sum(1), diff, atol=1.e-11)
                np.testing.assert_allclose(diff@c / (diff@diff),
                    [float(row[t+"_projection"]) for t in ("gas", "gravity", "weight")],
                    atol=1.e-11, rtol=1.e-11)
                assert int(row["fixed_opposite"]) == ((y[:,2]-y[:,0])*(y[:,7]-y[:,5]) < 0).sum()
            for label, mask in (("all", np.ones(len(x),bool)), ("gas",gas), ("inward",inward),
                                ("matched_inward",inward & match)):
                use = (categories == "random") & mask
                out.append(dict(epoch=epoch, radius=r, selection=label,
                                n=int(use.sum()), opposite=int(opposite[use].sum()),
                                q_greater_on_l=int((x[use,12] > x[use,10]).sum()),
                                q_greater_on_q=int((x[use,13] > x[use,11]).sum())))
    return out


def groups(p):
    tree = cKDTree(p, boxsize=256)
    i, j = tree.query_pairs(8., output_type="ndarray").T
    graph = coo_matrix((np.ones(len(i)), (i,j)), shape=(len(p),len(p)))
    count, labels = connected_components(graph, directed=False)
    sizes = np.bincount(labels)
    assert count == len(sizes)
    return labels, sizes


def counts(x, y):
    valid = ((x > 0) & (y > 0)).all(1)
    return valid, valid & (x > y).all(1), valid & (y > x).all(1)


def order(epoch, tol, p, v, isolated, component):
    nl, nq, ll, ql, lq, qq = v.transpose(2,0,1)
    np.testing.assert_allclose(ll-nl, ql-nq, rtol=1.e-11, atol=1.e-11)
    good = (v > 0).all(axis=(1,2))
    cases = [("native", ll, qq), ("native_common", ll, qq), ("gas_l", ll, lq), ("gas_q", ql, qq)]
    rows = []
    for label, x, y in cases:
        valid, lwin, qwin = counts(x, y)
        if label != "native":
            valid &= good
        for tag, use in (("all", valid), ("isolated", valid & isolated)):
            selected = component[use]
            sizes = np.bincount(selected)
            weight = 1./sizes[selected]
            n = int(use.sum())
            assert n > 0
            assert np.isclose(weight.sum(), (sizes > 0).sum())
            rows.append(dict(epoch=epoch, dex=tol, comparison=label, sample=tag, n=n,
                             l_both=int(lwin[use].sum()), q_both=int(qwin[use].sum()),
                             components=int((sizes>0).sum()),
                             equal_component_l=np.average(lwin[use], weights=weight),
                             equal_component_q=np.average(qwin[use], weights=weight)))
        if label == "native":
            for side in (8,16):
                for offset in product((0,side//2), repeat=3):
                    block = (p[valid]+offset)%256//side
                    _, idx, num = np.unique(block, axis=0, return_inverse=True, return_counts=True)
                    w = 1./num[idx.reshape(-1)]
                    blocks.append(dict(epoch=epoch, dex=tol, side=side, x=offset[0], y=offset[1],
                                       z=offset[2], occupied=len(num), l_both=np.average(lwin[valid], weights=w),
                                       q_both=np.average(qwin[valid], weights=w)))
    return rows


def kinematics(epoch, flow, f, component, pos, use):
    h = {m:flow["models"][m]["meta"]["hubble_kms_mpc"] for m in ("l","q")}
    rows = []
    for m in ("l","q"):
        a = np.stack([f[m+str(r)][use] for r in (2,4)], axis=1)
        assert a.shape == (len(pos),2,8) and np.isfinite(a).all()
        core = (a[:,0,0] > 1) & (a[:,0,0] > a[:,1,0])
        rate = a[:,:,1]*h[m]
        # Each principal rate stored in the source includes the model's Hubble flow.
        weakest = (1.-a[:,:,4])*h[m]
        for t, threshold in h.items():
            both = (rate > threshold).all(1)
            robust = both & core & (a[:,:,5:7]*h[m] > threshold).all(axis=(1,2))
            axes = (weakest > threshold).all(1)
            metrics = dict(contracting_both=int(both.sum()), core_and_contracting=int((core&both).sum()),
                           stable_core=int(robust.sum()), three_axes=int(axes.sum()),
                           stable_core_three_axes=int((axes&robust).sum()))
            if m == t and use.all():
                for key,value in metrics.items():
                    assert value == flow["counts"][key][m]
            rows.append(dict(epoch=epoch, dex=.03 if use.all() else .01, model=m,
                             threshold_model=t, H=threshold, n=len(a), **metrics,
                             regions=len(np.unique(component[both])),
                             stable_regions=len(np.unique(component[robust])),
                             max_min_K=rate.min(1).max()))
            if m == t and use.all():
                for i in np.flatnonzero(both):
                    selected.append(dict(epoch=epoch, model=m, x=pos[i,0], y=pos[i,1], z=pos[i,2],
                                         region=component[i], k2=rate[i,0], k4=rate[i,1],
                                         core=int(core[i]), stable=int(robust[i]), axes=int(axes[i])))
    return rows


assert groups(np.array([[0,0,0],[248,0,0],[9,0,0]]))[1].tolist() == [2,1]
blocks, rates, ordering, selected, fixed = [], [], [], [], []
results = {}
for epoch in ("early","late"):
    base = Path(epoch)
    grid, flow, previous = [read(base / key) for key in ("grid","flow","terms")]
    assert grid["mode"] == flow["mode"] == previous["mode"] == epoch
    assert abs(grid["epoch"] - previous["epoch"]) < 1.e-12 and grid["epoch"] == flow["epoch"]
    fixed.extend(terms(epoch, base / "terms"))
    results[epoch] = {}
    with np.load(base/"flow/flow.npz",allow_pickle=False) as f, np.load(base/"grid/matches.npz",allow_pickle=False) as z:
        np.testing.assert_array_equal(z["xyz"], f["xyz"])
        assert grid["all"]["n"] == flow["n"] == len(z["xyz"])
        v = z["values"]
        assert (v[:,:,:2] > 0).all()
        for tol in (.03,.01):
            use = (abs(np.log10(v[:,:,0]/v[:,:,1])) <= tol).all(1)
            p = f["xyz"][use]
            prior = grid["counts"][str(tol)]
            assert len(p) == prior["joint"]
            index, sizes = groups(p)
            single = sizes[index] == 1
            assert single.sum() == prior["isolated"]
            if tol == .03:
                assert use.all()
                np.testing.assert_array_equal(single, z["nearest"]>8)
                np.testing.assert_array_equal((v[use]>0).all(axis=(1,2)).sum(), grid["all"]["all_inward"])
            results[epoch][str(tol)] = dict(sites=len(p), components=len(sizes), isolated=int(single.sum()),
                                            largest=int(sizes.max()))
            ordering.extend(order(epoch,tol,p,v[use],single,index))
            rates.extend(kinematics(epoch,flow,f,index,p,use))
write("random",fixed)
write("ordering",ordering)
write("rates",rates)
write("blocks",blocks)
write("contracting",selected)
print(json.dumps(results, indent=2, allow_nan=False))
