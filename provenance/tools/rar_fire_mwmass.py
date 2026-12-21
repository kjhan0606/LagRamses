"""Vary stellar mass at fixed FIRE baryon geometry, solving QUMOND at every trial."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.interpolate import PchipInterpolator

sys.path.insert(0, ".")
from native import SI, assign, check, field_at, phantom, poisson, unit, write
from remote import BASE, Remote


class Snapshot(Remote):
    block = 16 * 1024**2


def read_sources(host, audit):
    pin = json.loads(Path("pin.json").read_text())
    assert pin["run"] == host + "_res7100" and audit["host"] == host
    head = pin["header"]
    h, a = head["HubbleParam"], head["Time"]
    center = np.array(pin["center"])
    box = head["BoxSize"] / h
    cloud = {0: [], 4: []}
    received = 0
    with open("ranges.tsv", "x") as log:
        for i, part in enumerate(pin["parts"]):
            url = BASE + pin["run"] + f"/output/snapdir_600/snapshot_600.{i}.hdf5"
            assert part["url"] == url
            with Snapshot(url, log, 5 * 1024**3) as src, h5py.File(src, "r") as f:
                assert (src.size, src.etag) == (part["size"], part["etag"])
                for key, val in head.items():
                    np.testing.assert_array_equal(f["Header"].attrs[key], val)
                np.testing.assert_array_equal(f["Header"].attrs["NumPart_ThisFile"], part["counts"])
                for j in cloud:
                    n = part["counts"][j]
                    if not n:
                        continue
                    group = f[f"PartType{j}"]
                    assert n == len(group["Coordinates"]) == len(group["Masses"])
                    for start in range(0, n, 524288):
                        sl = slice(start, start + 524288)
                        x = group["Coordinates"][sl].astype(float) / h - center
                        x = a * (x - box * np.rint(x / box))
                        keep = np.linalg.norm(x, axis=1) <= 30
                        if keep.any():
                            m = group["Masses"][sl].astype(float)[keep] * (1.e10 / h)
                            assert np.isfinite(m).all() and m.min() > 0
                            cloud[j].append(np.column_stack((x[keep], m)))
                received += sum(len(z) for z in src.cache.values())
                assert received < 24 * 1024**3
            print(host, "part", i, "bytes", received, flush=True)
    return {j: np.vstack(parts) for j, parts in cloud.items()}


def measure(host, cloud, audit, ref, n, length, cut):
    data = ref[(ref["n"] == n) & (ref["L"] == length) & (ref["cut"] == cut)]
    r = data["r"]
    np.testing.assert_array_equal(r, np.arange(.75, 18, .5))
    axis = np.array(audit["gas_axis"])
    e1 = unit(np.cross(axis, np.eye(3)[np.argmin(abs(axis))]))
    angle = np.arange(256) * 2 * np.pi / 256
    rays = np.cos(angle[:, None]) * e1 + np.sin(angle[:, None]) * np.cross(axis, e1)
    points = (r[:, None, None] * rays).reshape(-1, 3)
    dx = length / n

    def potential(j):
        p = cloud[j]
        p = p[np.linalg.norm(p[:, :3], axis=1) <= cut]
        k = audit["limits_kpc"].index(cut)
        assert len(p) == audit["inside"][j][k]
        np.testing.assert_allclose(p[:, 3].sum(), audit["mass"][j][k], rtol=1.e-10)
        return poisson(assign([p[i:i+524288] for i in range(0, len(p), 524288)], n, dx), dx, .25)

    def radial(phi):
        vec = field_at(phi, dx, points).reshape(len(r), len(rays), 3)
        return -SI * np.einsum("ijk,jk->ij", vec, rays).mean(axis=1)

    stars, gas = potential(4), potential(0)
    gs, gg = radial(stars), radial(gas)
    np.testing.assert_allclose(gs + gg, data["bar"], rtol=2.e-9, atol=1.e-22)
    dark = data["native"] - data["bar"]
    fit = (r >= 7.25) & (r <= 9.75)
    test = (r >= 3.25) & (r <= 13.75)
    assert fit.sum() == 6 and test.sum() == 22
    rows = []
    meta = dict(host=host, n=n, L=length, cut=cut)

    def solve(factor, label):
        phi = gas + factor * stars
        boost = poisson(phantom(phi, dx), dx)
        q = radial(phi + boost)
        bar = gg + factor * gs
        native = bar + dark
        np.testing.assert_allclose(q, bar + radial(boost), rtol=2.e-9, atol=1.e-22)
        if factor == 1.:
            np.testing.assert_allclose(q, data["Q"], rtol=2.e-9, atol=1.e-22)
        for arr in (q, bar, native, data["rot"]):
            assert np.isfinite(arr).all() and arr[test].min() > 0
        for i in np.where(test)[0]:
            rows.append(dict(**meta, trial=label, factor=factor, r=r[i], star=gs[i],
                             gas=gg[i], dark=dark[i], Q=q[i], native=native[i],
                             original=data["native"][i], rot=data["rot"][i]))
        print(host, n, label, factor, flush=True)
        return np.log10(q[fit]).mean()

    grid = np.arange(8, 16) / 10
    pred = np.array([solve(f, "scan") for f in grid])
    assert np.all(np.diff(pred) > 0)
    roots = []
    for target, col in (("gravity", "native"), ("motion", "rot")):
        obs = np.log10(data[col][fit]).mean()
        if not pred[0] <= obs <= pred[-1]:
            roots.append(dict(**meta, target=target, status="outside", factor="", error_dex=""))
            continue
        f = float(PchipInterpolator(pred, grid, extrapolate=False)(obs))
        delta = solve(f, target) - obs
        assert abs(delta) < 1.e-4
        roots.append(dict(**meta, target=target, status="matched", factor=f, error_dex=delta))
    return rows, roots


if __name__ == "__main__":
    check()
    host = Path("host.txt").read_text().strip()
    audit = json.loads(Path("audit.json").read_text())
    ref = np.genfromtxt("original.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
    assert np.all(ref["host"] == host)
    cloud = read_sources(host, audit)
    rows, roots = [], []
    for spec in [(256, 64, 20), (384, 96, 30), (512, 64, 20)]:
        profile, matches = measure(host, cloud, audit, ref, *spec)
        rows.extend(profile)
        roots.extend(matches)
        write("roots_" + str(spec[0]), matches)
    write("profiles", rows)
    write("matches", roots)
    print("MW_MASS_VERIFIED")
