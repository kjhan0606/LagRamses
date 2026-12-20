"""Extract only the central 20 kpc and audit species counts and mass in the MHD+ release."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, ".")
from remote import BASE, Remote


class Snapshot(Remote):
    block = 8*1024**2


host = Path("host.txt").read_text().strip()
meta = json.loads(Path("pin.json").read_text())
assert meta["run"].startswith(host+"_res")
head = meta["header"]
h, a = head["HubbleParam"], head["Time"]
box = head["BoxSize"]/h
pos, vel = np.array(meta["center"]), np.array(meta["velocity"])
info = dict(host=host, center=pos.tolist(), systemic=vel.tolist(), aperture_kpc=20,
            bytes_read=0, nearest_coarse_kpc=None)
chunks = dict(gas=[], star=[], dm=[])
counts = np.zeros(6, dtype=int)
mass = dict.fromkeys(chunks, 0.)
with open("ledger.tsv", "x") as ledger:
    for i, desc in enumerate(meta["parts"]):
        assert desc["url"].startswith(BASE+"mhd/"+meta["run"]+"/output/")
        with Snapshot(desc["url"], ledger, 6*1024**3) as raw, h5py.File(raw, "r") as f:
            assert (raw.etag, raw.size) == (desc["etag"], desc["size"])
            attrs = f["Header"].attrs
            for k, val in head.items():
                np.testing.assert_array_equal(attrs[k], val)
            np.testing.assert_array_equal(attrs["NumPart_ThisFile"], desc["counts"])
            for p, key in [(2, "coarse"), (4, "star"), (1, "dm"), (0, "gas")]:
                n = desc["counts"][p]
                if not n:
                    continue
                g = f["PartType"+str(p)]
                for j in range(0, n, 524288):
                    sl = slice(j, j+524288)
                    x = g["Coordinates"][sl].astype(float)/h-pos
                    x = a*(x-box*np.rint(x/box))
                    r = np.linalg.norm(x, axis=1)
                    counts[p] += len(r)
                    assert np.isfinite(r).all()
                    if p == 2:
                        info["nearest_coarse_kpc"] = min(info["nearest_coarse_kpc"] or box, float(r.min()))
                        assert r.min() > 20., "coarse particle within mass aperture"
                        continue
                    take = r <= 20.
                    if not take.any():
                        continue
                    m = g["Masses"][sl][take].astype(float)*(1.e10/h)
                    mass[key] += float(m.sum())
                    cols = [x[take], m]
                    if p != 1:
                        cols.append(np.sqrt(a)*g["Velocities"][sl][take].astype(float)-vel)
                    if p == 0:
                        neutral = g["NeutralHydrogenAbundance"][sl][take].astype(float)
                        assert neutral.min() >= 0 and neutral.max() <= 1.00001
                        cols.append(neutral)
                    chunks[key].append(np.column_stack(cols))
                print(host, i, key, counts[p], flush=True)
            info["bytes_read"] += sum(len(z) for z in raw.cache.values())
np.testing.assert_array_equal(counts, head["NumPart_Total"])
data = {}
for key, parts in chunks.items():
    z = np.concatenate(parts)
    r = np.linalg.norm(z[:, :3], axis=1)
    assert r.max() <= 20. and np.isfinite(z).all() and z[:, 3].min() > 0
    np.testing.assert_allclose(z[:, 3].sum(), mass[key], rtol=1.e-12)
    info[key] = dict(count=len(z), mass_Msun=mass[key])
    data[key] = z
    if key == "star":
        for limit in (2, 8):
            take = r < limit
            assert take.any()
            cen = np.average(z[take], axis=0, weights=z[take, 3])
            info[f"star_offset_{limit}"] = dict(kpc=cen[:3].tolist(), kms=cen[4:7].tolist())
    if key == "gas":
        info["neutral_proxy_Msun"] = float(z[:, 3]@z[:, 7])
        assert info["neutral_proxy_Msun"] > 0.
assert sum(z.nbytes for z in data.values()) < 900*1024**2
np.savez_compressed("native.npz", **data)
with np.load("native.npz", allow_pickle=False) as f:
    for key, z in data.items():
        np.testing.assert_array_equal(f[key], z)
Path("audit.json").write_text(json.dumps(info, allow_nan=False, indent=2)+"\n")
print("FIRE_MHD_GAS_VERIFIED")
