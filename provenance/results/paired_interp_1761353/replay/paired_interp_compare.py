"""Cross-check six 64/128 AMR controls from their saved thermal and density records."""
from pathlib import Path
from math import fsum
import json
import csv
import sys
import numpy as np
from paired_entropy import volumes, measure, localize


def pack(source, target):
    """Retain z=47 brackets, two levels of stage integrals and the final leaves."""
    from paired_dual_audit import phases
    for label in ("zero", "unit"):
        for mode in (1, 2):
            folder = source / (label + str(mode)) / "n60"
            h, e = phases((folder/"run/run.log").read_text(), 60, 6)
            gas = np.fromfile(folder/"run/gas_base.bin", "<f8").reshape(61, 4105)
            j = int(np.searchsorted(gas[:, 1], 1./48))
            with np.load(folder/"endpoint.npz") as d:
                np.savez_compressed(target/(label+str(mode)+".npz"),
                                    phase=h, gas=gas[[0, j-1, j]], endpoint=e[-1], final=d["final"])


def modes(row):
    x = row[9:].reshape(16, 16, 16)
    wave = np.fft.fftfreq(16) * 16
    x2 = wave*wave
    j2 = x2[:, None, None]+x2[None, :, None]+x2[None, None, :9]
    keep = (j2>0)&(j2<=49)
    assert keep.sum()+keep[:, :, 1:].sum() == 1418
    f = np.fft.rfftn(x/x.mean()-1.) / x.size
    f[:, :, 1:] *= np.sqrt(2.)
    return f[keep]


def growth(g):
    i, a, b = g[[0, -2, -1]]
    assert a[0] == 54 and b[0] == 55 and a[1] < 1./48. < b[1]
    fraction = (1./48. - a[1]) / (b[1] - a[1])
    return (1.-fraction)*modes(a) + fraction*modes(b) - modes(i)


def energy(h, end):
    assert h.shape == (60, 5, 2, 9) and end.shape == (2, 9)
    assert np.all(h[:, [0, 1, 3, 4], :, 7] > 0)
    u0 = fsum(h[0, 0, :, 5])
    diff = (h[:, 3, :, 5] - h[:, 2, :, 5]).ravel()
    tr = (h[:, 2, :, 5] - h[:, 1, :, 5]).ravel()
    growth = fsum(end[:, 5])/u0
    np.testing.assert_allclose(growth, 1.+(fsum(diff)+fsum(tr))/u0, rtol=0., atol=1e-8)
    return growth, fsum(diff)/u0, fsum(tr)/u0


def witness(start, end, n):
    # Direct second computation in log K, with integer coordinates and face adjacency.
    width = n//4
    keys = np.arange(n**3)
    x = np.column_stack(np.unravel_index(keys, (n, n, n)))
    d = np.abs(x - (n-1.)/2.)-width/2.
    out = d.max(1) > 0.
    edge = np.zeros(len(start), bool)
    face = edge.copy()
    edge[:out.sum()] = d[out].max(1) < 1.
    face[:out.sum()] = np.logical_and(edge[:out.sum()], (d[out]>0).sum(axis=1)==1)
    weights = end[:, 0].copy()
    weights[:out.sum()] *= 8.
    weights /= fsum(weights)
    a, b = [np.log(z[:, 1])-(5./3.)*np.log(z[:, 0]) for z in (start, end)]
    change = fsum(weights*b) - fsum(start[:, 0]*a*volumes(n))/fsum(start[:, 0]*volumes(n))
    low = b < a.min() + np.log1p(-1.e-10)*(5./3.)
    bad = fsum(weights[low])
    return dict(mass=bad, edge=fsum(weights[low & edge]), minimum=np.exp(b.min()-a.min()),
                dlogK=change, face=fsum(weights[low & face]), n=int(low.sum()),
                n_edge=int((low&edge).sum()), n_face=int((low&face).sum()))


def run(folder):
    check = json.loads((folder/"audit.json").read_text())
    init = np.load(folder/"endpoints.npz")
    n = 64
    start = init["start64"]
    vol = volumes(n)
    rows, changes = [], {}
    for beta, label in enumerate(["zero", "unit"]):
        for mode in (0, 1, 2):
            tag = label + str(mode)
            if not mode:
                archive = folder / ("64_" + label + ".npz")
                reference = check["64_" + label]
                z = init[label+"64"]
            else:
                archive = folder / (tag+".npz")
                reference = json.loads((folder/(tag+".json")).read_text())
                z = np.load(archive)["final"]
            np.testing.assert_allclose(reference["a_end"], check["64_unit"]["a_end"], atol=0., rtol=0.)
            a, b = [np.column_stack((arr, vol)) for arr in (start, z)]
            stats = measure(a, b)
            reg = localize(a, b, n)
            other = witness(start, z, n)
            np.testing.assert_allclose([stats["mass_below"], reg["base_edge_below"],
                                        stats["minimum_K_ratio"], stats["dlogK"]],
                                       [other[k] for k in ("mass", "edge", "minimum", "dlogK")],
                                       atol=2e-13, rtol=0.)
            assert other["n"] == stats["n_below"]
            if mode:
                for k, v in {**stats, **reg}.items():
                    np.testing.assert_allclose(v, reference["thermal"][k], atol=2e-14, rtol=1e-12)
            with np.load(archive) as tables:
                g = tables["gas"][[0, -2, -1]]
                u, c, tr = energy(tables["phase"], tables["endpoint"])
            np.testing.assert_allclose([u, c, tr, u], [reference["final_U_over_U0"],
                reference["commit_dU_over_U0"], reference["transport_dU_over_U0"],
                stats["U_over_U0"]], atol=3e-12, rtol=0.)
            if not rows:
                first = g.copy()
            np.testing.assert_array_equal(g[0], first[0])
            np.testing.assert_array_equal(g[:, :4], first[:, :4])
            dv = growth(g)
            changes[beta, mode] = dv
            dx = np.linalg.norm(dv-changes[beta, 0])/np.linalg.norm(changes[beta, 0])
            if mode:
                np.testing.assert_allclose(dx, reference["reference_growth_distance"], atol=2e-12, rtol=0.)
            row = dict(beta=beta, mode=mode, z=1./reference["a_end"]-1., U=u, correction=c,
                       transport=tr, dlogK=stats["dlogK"], cap_loss=stats["deficit"],
                       minimum=other["minimum"], mass=other["mass"], cells=other["n"],
                       edge=other["edge"], face=other["face"], edge_cells=other["n_edge"],
                       face_cells=other["n_face"], edge_mass=reg["base_edge_mass"],
                       edge_min=reg["base_edge_min"], fine_mass_below=reg["fine_edge_below"]+reg["fine_bulk_below"],
                       fraction_edge=other["edge"]/other["mass"] if other["mass"] else 0.,
                       growth_distance_z47=dx, pre_min=reference["precommit_min"])
            rows.append(row)
            print(beta, mode, " ".join(f"{k}={row[k]:.8g}" for k in
                ("U", "dlogK", "minimum", "cells", "mass", "fraction_edge", "edge_min", "growth_distance_z47")))
    for row in rows:
        m = row["mode"]
        row["beta_distance_z47"] = np.linalg.norm(changes[0, m]-changes[1, m])/np.linalg.norm(changes[0, m])
    with open("comparison.csv", "x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("Verified the six density responses, thermal budgets and leaf distributions.")


if __name__ == "__main__":
    if len(sys.argv) == 2:
        pack(Path(sys.argv[1]), Path("."))
    run(Path("."))
