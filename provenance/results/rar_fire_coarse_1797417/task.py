"""Characterize the failed MHD+ cleanliness cut without reading velocities."""
import csv
import json
import sys
from pathlib import Path
import h5py
import numpy as np

sys.path.insert(0, ".")
from remote import Remote


class Source(Remote):
    block = 8*1024**2


host = Path("host.txt").read_text().strip()
assert host in ("m11a", "m11b")
meta = json.loads(Path("pin.json").read_text())
assert meta["run"] == host+"_res2100"
a, h, box = [meta["header"][k] for k in ("Time", "HubbleParam", "BoxSize")]
centre = np.array(meta["center"])
coarse = []
stars = []
with open("ranges.tsv", "x") as ledger:
    for i, part in enumerate(meta["parts"]):
        with Source(part["url"], ledger, 1024**3) as s, h5py.File(s, "r") as f:
            assert (s.etag, s.size) == (part["etag"], part["size"])
            for code, out in ((2, coarse), (4, stars)):
                group = f[f"PartType{code}"]
                x = group["Coordinates"][:].astype(float)-h*centre
                x = (x-box*np.rint(x/box))*(a/h)
                r = np.linalg.norm(x, axis=1)
                assert len(r) == part["counts"][code] and np.isfinite(r).all()
                take = r <= 20.
                # Only query masses for chunks with particles inside the aperture.
                if take.any():
                    m = group["Masses"][:][take].astype(float)*1.e10/h
                    assert np.isfinite(m).all() and m.min() > 0
                    out.append(np.column_stack([x[take], m, r[take]]))
                print(i, code, r.min(), take.sum(), flush=True)
lo, star = [np.concatenate(parts) for parts in (coarse, stars)]
assert len(lo) > 0 and lo[:, 4].min() <= 20.
inner = star[star[:, 4] < 2.]
cen = np.average(inner[:, :3], axis=0, weights=inner[:, 3])
rows = []
for rad in (2., 5., 7., 10.25, 10.5, 15., 20.):
    row = dict(radius=rad)
    for key, data in (("coarse", lo), ("stars", star)):
        keep = data[:, 4] <= rad
        row[key+"_n"] = keep.sum()
        row[key+"_Msun"] = data[keep, 3].sum()
    rows.append(row)
with open("census.csv", "x", newline="") as out:
    w = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
report = dict(host=host, nearest_kpc=float(lo[:, 4].min()), inner_offset_kpc=cen.tolist(),
              excluded=True, counted=int(len(lo)))
Path("exclusion.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
print("FIRE_COARSE_VERIFIED")
