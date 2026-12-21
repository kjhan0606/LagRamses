"""Separate coherent and local changes in peculiar velocity at two epochs."""
import json
from pathlib import Path

import numpy as np

from peak_qpp_response import (A_INITIAL, TARGET, data, inputs, measure, output,
                               reduce, site, size, verify)


def parts(v, width):
    # Cubes have equal volumes and isotropic second moments. The three
    # columns of the least-squares design have unit mean square.
    x = np.indices((width,)*3, dtype=float).reshape(3, -1)
    x -= (width-1)/2
    x /= x.std(axis=1, keepdims=True)
    y = v.reshape(3, -1, width**3).transpose(1, 0, 2)
    bulk = y.mean(axis=2, keepdims=True)
    local = y - bulk
    gradient = local @ x.T / x.shape[1]
    iso = (np.trace(gradient, axis1=1, axis2=2)/3)[:, None, None]*np.eye(3)
    sym = (gradient + gradient.swapaxes(1, 2))/2
    result = dict(bulk=bulk-bulk.mean(axis=0), isotropic=iso, shear=sym-iso,
                  rotation=gradient-sym, remainder=local-gradient@x)
    # Mean square vector speeds add, including the between-parent term.
    np.testing.assert_allclose(sum(dot(a, a) for a in result.values()),
                               dot(y-bulk.mean(axis=0), y-bulk.mean(axis=0)),
                               rtol=2.e-11, atol=0)
    return result


def dot(a, b):
    assert a.shape == b.shape
    return np.sum(a*b)/(a.shape[0]*(a.shape[2] if a.shape[2] != 3 else 1))


def test():
    verify()
    x = np.indices((8,)*3, dtype=float).reshape(3, -1)-3.5
    x /= x.std(axis=1, keepdims=True)
    spin = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0]])
    v = (np.eye(3)+np.diag([1, -1, 0])+spin)@x
    v[0] += x[0]*x[1]
    p = parts(np.hstack([v-1, v+1]), 8)
    np.testing.assert_allclose([dot(a, a) for a in p.values()], [3, 3, 2, 2, 1],
                               rtol=1.e-12, atol=0)


def compare(fields, ref, width, stats, prior):
    q, n, l = [a[1:4] for a in fields]
    g = parts(q-n, width)
    d = parts(q-l-ref[1:], width)
    rows = {}
    for key, a in g.items():
        b = d[key]
        gg, dd, gd = dot(a, a), dot(b, b), dot(a, b)
        rows[key] = dict(response_ms=1000*np.sqrt(gg), residual_ms=1000*np.sqrt(dd),
                         projection=gd/dd, alignment=gd/np.sqrt(gg*dd))
        if prior:
            old = prior[key]
            cross = dot(a, old)
            rows[key].update(growth=np.sqrt(gg/dot(old, old)),
                             time_cosine=cross/np.sqrt(gg*dot(old, old)))
    for mode in ("full", "within"):
        keys = [k for k in g if k != "bulk" or mode == "full"]
        s = stats[mode]["velocity_kms"]
        power = sum(dot(d[k], d[k]) for k in keys)
        np.testing.assert_allclose(
            [np.sqrt(sum(dot(g[k], g[k]) for k in keys)), np.sqrt(power),
             sum(dot(g[k], d[k]) for k in keys)/power],
            [s["q_minus_n"], s["q_minus_l_after_reference"], s["signed_projection"]],
            rtol=2.e-10, atol=1.e-13)
    return rows, g


def main():
    test()
    baseline = data(Path("previous.json")) if site["site"] == "q_PP" else None
    initial, eq = inputs("q")
    lcdm, el = inputs("l")
    initial -= lcdm
    del lcdm
    report = dict(site=site["site"], original_xyz=site["original_xyz"], samples=size, ic_error=dict(q=eq, l=el))
    prior = {}
    for epoch, target, steps, indices in [
        ("early", TARGET, (8, 8, 9), (1, 1, 1)),
        ("late", .011699877790578905, (160, 160, 63), (2, 1, 1)),
    ]:
        ref = initial.copy()
        ref[1:] *= A_INITIAL/target
        fields, dx = zip(*(output(b, directory=b if epoch=="early" else b+"1",
                                  index=i, target=target, step=s)
                           for b, s, i in zip("qnl", steps, indices)))
        np.testing.assert_allclose(dx, dx[0], rtol=1.e-7, atol=0)
        record = report[epoch] = dict(a=target, z=1/target-1, dx_kpc=dx[0], steps_qnl=steps)
        for level, width in (("l14", 64), ("l11", 8)):
            if width == 8:
                fields, ref = [reduce(v) for v in fields], reduce(ref)
            stats = measure(fields, ref, width**3)
            if epoch == "early" and baseline is not None:
                for mode in stats:
                    for field, row in stats[mode].items():
                        for key, value in row.items():
                            np.testing.assert_allclose(value, baseline[level][mode][field][key],
                                                       rtol=1.e-10, atol=1.e-15)
            stats["components"], prior[level] = compare(fields, ref, width, stats, prior.get(level))
            record[level] = stats
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
