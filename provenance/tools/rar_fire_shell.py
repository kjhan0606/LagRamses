"""Outer masses of m11b, using the same snapshot and centre as the 20 kpc experiment."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, ".")
from remote import BASE, Remote


class Snapshot(Remote):
    block = 8 * 1024**2


meta = json.loads(Path("host.json").read_text())
assert meta["run"] == "m11b_res2100" and meta["r200m_approx_kpc"] == 114
assert meta["particles"]["coarse"]["closest_kpc"] > 114
with open("probe.tsv") as f:
    pins = {a: (b, int(c)) for a, b, c, *_ in csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)}
shell = {}
records = []
url = BASE + meta["run"] + "/output/snapshot_600.hdf5"
with open("ranges.tsv", "x") as ledger, Snapshot(url, ledger, 3*1024**3) as stream, \
        h5py.File(stream, "r") as snap, np.load("m11b_native.npz") as core, np.load("enclosed.npz") as profile:
    assert (stream.etag, stream.size) == pins[url]
    hdr = snap["Header"].attrs
    h, a = float(hdr["HubbleParam"]), float(hdr["Time"])
    box = float(hdr["BoxSize"]) / h
    assert (h, a, box) == (meta["h"], meta["scale_factor"], meta["box_ckpc"])
    assert not profile["coarse_count"].any() and profile["radius"][-1] == 50
    for num, name in [(4, "star"), (0, "gas"), (1, "dm")]:
        parts = []
        group = snap["PartType" + str(num)]
        ref = meta["particles"][name]
        n = len(group["Masses"])
        assert n == ref["snapshot_n"]
        for i in range(0, n, 524288):
            sl = slice(i, i + 524288)
            x = group["Coordinates"][sl].astype(float)/h - meta["center_ckpc"]
            x = (x - box*np.rint(x/box))*a
            keep = np.linalg.norm(x, axis=1) <= 114.
            if keep.any():
                m = group["Masses"][sl][keep].astype(float)*(1.e10/h)
                parts.append(np.column_stack([x[keep], m]))
        p = np.concatenate(parts)
        assert np.isfinite(p).all() and p[:, 3].min() > 0 and len(p) == ref["n_inside"]
        np.testing.assert_allclose(p[:, 3].sum(), ref["mass_inside"], rtol=1.e-10)
        dist = np.linalg.norm(p[:, :3], axis=1)
        np.testing.assert_array_equal(p[dist <= 20.], core[name][:, :4])
        bins = np.searchsorted(profile["radius"], dist)
        counts = np.bincount(bins, minlength=5001).cumsum()[:-1]
        mass = np.bincount(bins, weights=p[:, 3], minlength=5001).cumsum()[:-1]
        np.testing.assert_array_equal(counts, profile[name + "_count"])
        np.testing.assert_allclose(mass, profile[name + "_mass"], rtol=1.e-10)
        shell[name] = p[dist > 20.]
        for cut in (20., 30., 40., 50., 80., 114.):
            use = dist <= cut
            records.append([name, cut, use.sum(), p[use, 3].sum()])
        print(name, len(shell[name]), "new particles", flush=True)
    print("bytes read", sum(map(len, stream.cache.values())))
with open("masses.csv", "x") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["species", "radius", "count", "mass"])
    w.writerows(records)
np.savez_compressed("shell.npz", **shell)
print("FIRE_SHELL_VERIFIED")
