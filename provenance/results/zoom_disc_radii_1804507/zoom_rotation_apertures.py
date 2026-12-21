"""Count collisionless parent particles at the radii used for the four zoom anchors."""
import csv
from pathlib import Path
import argparse

import numpy as np

from zoom_aperture_counts import collect_distances


def ring_radii(inputs, ddo47_distance_mpc=5.2):
    if not np.isfinite(ddo47_distance_mpc) or ddo47_distance_mpc <= 0:
        raise ValueError("Invalid DDO 47 distance")
    radii = {"NGC2403": [], "NGC7793": []}
    for line in (inputs / "sparc.mrt").read_text().splitlines():
        name = line[:11].strip()
        if name in radii:
            radii[name].append(float(line[19:25]))
    for name, n in (("NGC2403", 73), ("NGC7793", 46)):
        assert len(radii[name]) == n and np.all(np.diff(radii[name]) > 0)
    for name, column, scale, n in (
        ("DDO47", "r", ddo47_distance_mpc / 5.2, 7),
        ("NGC1744", "arcsec", 9300 * np.deg2rad(1/3600), 6),
    ):
        with (inputs / (name + ".csv")).open() as stream:
            radii[name] = sorted({float(row[column])*scale for row in csv.DictReader(stream)})
        assert len(radii[name]) == n and min(radii[name]) > 0
    return radii


def measure(inputs, ddo47_distance_mpc=5.2):
    radii = ring_radii(inputs, ddo47_distance_mpc)
    with open("targets.csv") as stream:
        names = {int(row["group"]): row["anchor"] for row in csv.DictReader(stream)
                 if row["engineering_shortlist"] == "True"}
    with open("apertures.csv") as stream:
        reference = {(int(row["group"]), row["center"]): row for row in csv.DictReader(stream)}
    rows = []
    seen = set()
    for t in collect_distances():
        group = t["group"]
        center = t["center"]["center_method"]
        key = group, center
        assert key not in seen
        seen.add(key)
        ref = reference[key]
        d = np.sort(np.concatenate(t["distances"]))
        assert len(d) == int(ref["parent_inside"]) and t["missing"] == 0
        np.testing.assert_allclose(d[t["rank"]-1], float(ref["mass_equivalent_radius_kpc"]), rtol=1e-12)
        name = names[group]
        assert max(radii[name]) < float(ref["r200_kpc"])
        counts = np.searchsorted(d, radii[name], side="right")
        for r, n in zip(radii[name], counts, strict=True):
            rows.append(dict(group=group, anchor=name, center=center, radius_kpc=r,
                             parent_enclosed=n, cdm_fine_mass_equivalents=n*t["fine"]))
    assert len(seen) == 30 and seen == set(reference)
    with (inputs / "ring_counts.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--ddo47-distance-mpc", type=float, default=5.2)
    args = parser.parse_args()
    measure(args.inputs, args.ddo47_distance_mpc)
