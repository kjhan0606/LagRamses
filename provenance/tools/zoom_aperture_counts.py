"""Measure parent particle counts in radial apertures for the six matched zoom targets."""
import configparser
import csv
import json
from pathlib import Path

import h5py
import numpy as np


def read_targets():
    with open("targets.csv") as f:
        rows = [r for r in csv.DictReader(f) if r["engineering_shortlist"] == "True"]
    assert len(rows) == 6
    records = []
    for row in rows:
        group, anchor = int(row["group"]), Path(row["anchor"])
        cfg = configparser.ConfigParser()
        cfg.read(f"g{group}_l.conf")
        low, high = [cfg["setup"].getint(k) for k in ("levelmin", "levelmax")]
        assert (low, high, cfg["setup"].getfloat("boxlength")) == (8, 12, 25)
        fine = 8 ** (high - low)
        target_rank = (1000000 + fine - 1) // fine
        candidate, = (c for c in json.loads((anchor/"center_sensitivity.json").read_text())["candidates"]
                      if c["group_id"] == group)
        with np.load(anchor/"candidate_traces.npz", allow_pickle=False) as f:
            traced = f[f"g{group}_r3_ids"]
        assert len(np.unique(traced)) == int(row["traced"])
        centers = candidate["centers"]
        assert len({c["center_method"] for c in centers}) == 5
        for center in centers:
            assert center["crossing_bracketed"]
            records.append(dict(group=group, center=center, pos=np.array(center["center_box"]),
                                trace=traced, fine=fine, rank=target_rank, distances=[], missing=0))
    return records


def collect_distances():
    targets = read_targets()
    path = Path(json.loads(Path("summary.json").read_text())["parent"])
    with h5py.File(path) as h:
        p = h["particles"]
        a = h["header"].attrs
        attr = lambda name: float(np.asarray(a[name]).item())
        np.testing.assert_allclose([attr("aexp"), attr("boxlen"), attr("boxlen_ini"), attr("h0")],
                                   [1, 1, 25, 67.36], rtol=1e-7)
        size = attr("boxlen_ini") * 1e5 / attr("h0") * attr("aexp")  # proper kpc
        n = len(p["mass"])
        assert n == 256**3
        for start in range(0, n, 262144):
            block = slice(start, min(start+262144, n))
            assert np.all(p["mass"][block] == 1/n)
            xyz = np.column_stack([p[f"x_{j}"][block] for j in (1, 2, 3)])
            ids = p["identity"][block]
            assert np.all((xyz >= 0) & (xyz < 1))
            for t in targets:
                radius = 1000*t["center"]["r200c_mpc"] / size
                dx = abs(xyz[:, 0] - t["pos"][0])
                near = np.minimum(dx, 1-dx) <= radius
                delta = xyz[near] - t["pos"]
                delta -= np.rint(delta)
                r2 = np.einsum("ij,ij->i", delta, delta)
                inside = r2 <= radius**2
                t["distances"].append(size*np.sqrt(r2[inside]))
                t["missing"] += int(np.count_nonzero(~np.isin(ids[near][inside], t["trace"])))
    return targets


def measure():
    rows = []
    for t in collect_distances():
        d = np.sort(np.concatenate(t["distances"]))
        center = t["center"]
        r200 = 1000*center["r200c_mpc"]
        assert len(d) >= t["rank"] and t["missing"] == 0
        row = dict(group=t["group"], center=center["center_method"], r200_kpc=r200,
                   parent_inside=len(d), missing_from_trace=t["missing"], fine_per_parent=t["fine"],
                   mass_equivalent_radius_kpc=d[t["rank"]-1], mass_equivalent_radius_over_r200=d[t["rank"]-1]/r200,
                   interpolated_n200=center["n200c_equiv"])
        for label, fraction in [("005", .05), ("010", .1), ("025", .25), ("050", .5)]:
            row["parent_inside_"+label] = int(np.searchsorted(d, fraction*r200, side="right"))
        rows.append(row)
    with open("apertures.csv", "x", newline="") as f:
        writer = csv.DictWriter(f, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    measure()
