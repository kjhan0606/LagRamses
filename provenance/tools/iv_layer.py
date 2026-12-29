"""Compare the midplane force with the one sampled by the gas in each ring."""
import csv
import json
from pathlib import Path

import numpy as np
from iv_live import (N, DX, X, S, BOX_KPC, R, RING_WIDTH, UNIT_L, UNIT_T, read_grafic,
                     stellar_density, gravity, ring_force, fast_poisson, fourth_order_force,
                     difference)


def profile(tag):
    field = "strong" if tag == "jump" else tag
    data = Path(tag)
    seed = json.loads((data/"seed.json").read_text())
    rho = read_grafic(data/"ic/ic_d", N)
    total = rho+stellar_density(N, seed)
    bar, q = gravity(total, field)
    n = fourth_order_force(fast_poisson(total, DX, 2), DX)
    with (data/"initial.csv").open() as f:
        previous = list(csv.DictReader(f))
    for col, predicted in (("gbar", bar), ("gravity", ring_force(q))):
        np.testing.assert_allclose([float(r[col]) for r in previous], predicted, rtol=1.e-10, atol=0.)
    z = X[None, :]*BOX_KPC
    rows = []
    for k, r in enumerate(R):
        mask = abs(S*BOX_KPC-r)<RING_WIDTH/2
        i, j = np.where(mask)
        c, s = X[i, None]/S[mask, None], X[j, None]/S[mask, None]
        w = rho[mask]
        zbar = np.sum(z*w)/w.sum()
        edge = w[:, [0, -1]].sum()/w.sum()
        row = dict(model=tag, radius_kpc=r, centroid_kpc=zbar, boundary_fraction=edge,
                   rotation=float(previous[k]["rotation"]))
        for key, force, col in (("bar", n, "gbar"), ("total", q, "gravity")):
            inward = -(c*force[0][mask]+s*force[1][mask])*UNIT_L/UNIT_T**2/100.
            # Use identical azimuthal and radial weights across both averages.
            row[key+"_layer"] = np.average(inward, weights=w)
            row[key+"_plane"] = np.average(inward[:, N//2-1:N//2+1].mean(1), weights=w.sum(1))
            row[key+"_standard"] = float(previous[k][col])
        rows.append(row)
    return rows


def main():
    all_rows, summary = [], {}
    for tag in ("weak", "strong", "jump"):
        rows = profile(tag)
        all_rows.extend(rows)
        out = {}
        for method in ("standard", "plane", "layer"):
            bar = [row["bar_"+method] for row in rows]
            for obs in ("total_"+method, "rotation"):
                d = difference(R, R[:3], R[4:], bar, [row[obs] for row in rows])
                assert d["D_dex"] is not None
                out[obs+"_"+method if obs == "rotation" else obs] = d["D_dex"]
        summary[tag] = out
    with open("layer.csv", "x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=all_rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_rows)
    Path("layer.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
