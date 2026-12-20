"""Read the native gas motions of FIRE-2 m11q after fixing the comparison criteria."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, ".")
from probe import PARTS, RUN, URL
from remote import Remote


class Snapshot(Remote):
    block = 8*1024**2


ref = json.loads(Path("host.json").read_text())
meta = json.loads(Path("metadata.json").read_text())
assert ref["run"] == RUN == "m11q_res880" and ref["last_clean_kpc"] >= 20.
pins = {}
with open("ranges.tsv") as stream:
    for url, tag, size, *_ in csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
        assert pins.setdefault(url, (tag, int(size))) == (tag, int(size))
centre = np.array(ref["center_ckpc"])
np.testing.assert_array_equal(centre, meta["center"])
h, scale, box = [ref[k] for k in ("h", "scale_factor", "box_ckpc")]
old = np.load("enclosed.npz", allow_pickle=False)
grid = old["radius"][:2000]
assert grid[-1] == 20. and not old["coarse_count"][:2000].any()
store = {name: [] for name in ("star", "gas", "dm")}
info = dict(run=RUN, bytes_read=0, radius_kpc=float(grid[-1]))
with open("ledger.tsv", "x") as ledger:
    track = URL+"track/host_coordinates.hdf5"
    with Remote(track, ledger, 32*1024**2) as raw, h5py.File(raw, "r") as t:
        assert pins[track] == (raw.etag, raw.size)
        np.testing.assert_array_equal(t["host.position"][600, 0], centre)
        systemic = t["host.velocity"][600, 0].astype(float)
        assert np.isfinite(systemic).all()
        info["bulk_kms"] = systemic.tolist()
    for part, (url, desc) in enumerate(zip(PARTS, meta["parts"], strict=True)):
        assert desc["url"] == url
        print(part, url, flush=True)
        with Snapshot(url, ledger, 4*1024**3) as raw, h5py.File(raw, "r") as f:
            assert pins[url] == (raw.etag, raw.size)
            hdr = f["Header"].attrs
            np.testing.assert_array_equal(hdr["NumPart_ThisFile"], desc["counts"])
            np.testing.assert_allclose([hdr["HubbleParam"], hdr["Time"], hdr["BoxSize"]/h],
                                       [h, scale, box], rtol=1.e-12)
            for p, key in [(4, "star"), (0, "gas"), (1, "dm")]:
                n = desc["counts"][p]
                if not n:
                    continue
                g = f["PartType"+str(p)]
                assert len(g["Masses"]) == len(g["Coordinates"]) == n
                for j in range(0, n, 524288):
                    sl = slice(j, j+524288)
                    x = g["Coordinates"][sl].astype(float)/h-centre
                    x = (x-box*np.rint(x/box))*scale
                    take = np.linalg.norm(x, axis=1) <= grid[-1]
                    if not take.any():
                        continue
                    values = [x[take], g["Masses"][sl][take].astype(float)*(1.e10/h)]
                    if p != 1:
                        values.append(np.sqrt(scale)*g["Velocities"][sl][take].astype(float)-systemic)
                    if p == 0:
                        neutral = g["NeutralHydrogenAbundance"][sl][take].astype(float)
                        assert neutral.min() >= 0 and neutral.max() <= 1.00001
                        values.append(neutral)
                    store[key].append(np.column_stack(values))
                print(part, key, sum(len(t) for t in store[key]), flush=True)
            info["bytes_read"] += sum(map(len, raw.cache.values()))
        del raw

for key, chunks in store.items():
    z = np.concatenate(chunks)
    assert np.isfinite(z).all() and z[:, 3].min() > 0
    idx = np.searchsorted(grid, np.linalg.norm(z[:, :3], axis=1))
    count = np.cumsum(np.bincount(idx, minlength=len(grid)))
    mass = np.cumsum(np.bincount(idx, weights=z[:, 3], minlength=len(grid)))
    np.testing.assert_array_equal(count, old[key+"_count"][:len(grid)])
    np.testing.assert_allclose(mass, old[key+"_mass"][:len(grid)], rtol=1.e-10)
    info[key] = dict(n=len(z), mass_Msun=float(mass[-1]))
    if key == "star":
        inner = np.linalg.norm(z[:, :3], axis=1) < 8.
        info["bulk_offset_kms"] = np.average(z[inner, 4:7], axis=0, weights=z[inner, 3]).tolist()
    if key == "gas":
        info["neutral_proxy_Msun"] = float(z[:, 3]@z[:, 7])
    store[key] = z
assert sum(z.nbytes for z in store.values()) < 3*1024**3
np.savez_compressed("m11q_native.npz", **store)
Path("aperture.json").write_text(json.dumps(info, allow_nan=False, indent=2)+"\n")
print("FIRE_Q_APERTURE_VERIFIED")
