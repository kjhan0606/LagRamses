"""Compare traced parent particles before committing resources to six zooms."""
import csv
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


def read(path):
    return json.loads(path.read_text())


def write_table(filename, rows):
    with open(filename, "x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def targets():
    seeds = []
    parent = None
    for anchor in ("NGC2403", "NGC1744", "NGC7793", "DDO47"):
        root = Path(anchor)
        meta = read(root/"summary.json")
        snapshot = Path(meta["parent_snapshot"]).resolve(strict=True)
        if parent is None:
            parent = snapshot
        assert snapshot == parent and abs(meta["parent_scale_factor"]-1) < 1.e-10
        assert meta["parent_IC_grid"] == [256]*3
        centers = {c["group_id"]:c for c in read(root/"center_sensitivity.json")["candidates"]}
        with (root/"shortlist.csv").open() as stream, np.load(root/"candidate_traces.npz") as archive:
            for row in csv.DictReader(stream):
                if not row["point_file"]:
                    continue
                gid = int(row["group_id"])
                assert row["passes_screen"] == "True" and row["point_file"] == f"points_g{gid}.txt"
                prefix = f"g{gid}_r3_"
                ids = archive[prefix+"ids"]
                xyz = archive[prefix+"cell_xyz"].astype(int)
                assert xyz.shape == (int(row["trace_r3_count"]), 3) and np.all((xyz>=0)&(xyz<256))
                np.testing.assert_array_equal((xyz+.5)/256, np.loadtxt(root/row["point_file"]))
                cells = np.ravel_multi_index(xyz.T, (256,)*3)
                assert len(np.unique(ids)) == len(np.unique(cells)) == len(xyz)
                assert set(archive[f"g{gid}_r2_ids"]) <= set(ids)
                fits = centers[gid]["centers"]
                assert len(fits)==5 and all(c["crossing_bracketed"] for c in fits)
                data = dict(anchor=anchor, group=gid, mass_msun=float(row["m200c_msun"]),
                            bbox_fraction=float(row["bbox_fraction"]), traced=len(ids),
                            min_particles_five_centers=min(c["n200c_equiv"] for c in fits))
                seeds.append((data, dict(zip(map(int,ids),map(int,cells))), xyz))
    return seeds, str(parent)


def run():
    seeds, parent = targets()
    records = [r for r, _, _ in seeds]
    assert len(set(r["group"] for r in records)) == len(records) == 8
    rows = []
    for (a, ids_a, xa), (b, ids_b, xb) in itertools.combinations(seeds, 2):
        shared = ids_a.keys() & ids_b.keys()
        assert all(ids_a[i] == ids_b[i] for i in shared)
        assert len(shared) == len(set(ids_a.values()) & set(ids_b.values()))
        # Minimum Chebyshev distance on the periodic parent lattice. A one-cell
        # collar around each trace intersects if and only if distance <= 2.
        distance = float(cKDTree(xa, boxsize=256).query(xb, k=1, p=np.inf)[0].min())
        assert distance.is_integer() and (distance == 0) == bool(shared)
        rows.append(dict(group_a=a["group"], group_b=b["group"], shared_ids=len(shared),
                         nearest_parent_cells=int(distance), one_cell_collars_overlap=distance<=2))
    valid = []
    for choice in itertools.combinations(records, 6):
        groups = {r["group"] for r in choice}
        if len({r["anchor"] for r in choice}) != 4 or min(r["min_particles_five_centers"] for r in choice)<500:
            continue
        if any(r["one_cell_collars_overlap"] for r in rows if {r["group_a"],r["group_b"]}<=groups):
            continue
        # Bounding-box volume is a staging proxy. It cannot predict aligned IC costs.
        valid.append((sum(r["bbox_fraction"] for r in choice), tuple(sorted(groups))))
    selected = min(valid)[1] if valid else ()
    for r in records:
        r["engineering_shortlist"] = r["group"] in selected
    write_table("targets.csv", records)
    write_table("overlap.csv", rows)
    print(json.dumps(dict(parent=parent, traced_candidates=len(records), pairs=len(rows),
                          feasible_six_sets=len(valid), suggested_groups=selected,
                          scope="Mass-selected z=0 collisionless parent. The one-cell collar tests planning geometry only."), indent=2))


if __name__ == "__main__":
    run()
