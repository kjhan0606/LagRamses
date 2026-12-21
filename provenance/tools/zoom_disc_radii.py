"""Sample the z=0 collisionless parent at the physical radii of four disc templates."""
import csv
from zipfile import ZipFile

import numpy as np

from zoom_aperture_counts import collect_distances


def read_csv(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))


def ring_radii():
    radii = {}
    with ZipFile("Rotmod_LTG_official.zip") as archive:
        for name in ("NGC2403", "NGC7793"):
            with archive.open(f"{name}_rotmod.dat") as stream:
                radii[name] = ("SPARC", np.loadtxt(stream, usecols=0))
    radii["NGC1744"] = ("forecast", [float(row["kpc"]) for row in read_csv("coverage.csv")
                                     if row["use"] == "True"])
    radii["DDO47"] = ("forecast", sorted({float(row["r"]) for row in read_csv("ddo.csv")
                                          if int(row["arcsec"]) in (120, 165, 210)}))
    for _, values in radii.values():
        assert len(values) >= 3 and np.all(np.isfinite(values))
        assert min(values) > 0 and np.all(np.diff(values) > 0)
    return radii


def main():
    radii = ring_radii()
    anchors = {int(row["group"]): row["anchor"] for row in read_csv("targets.csv")
               if row["engineering_shortlist"] == "True"}
    previous = {(int(row["group"]), row["center"]): row for row in read_csv("apertures.csv")}
    seen = set()
    with open("disc_counts.csv", "x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("group", "anchor", "radii_source", "center", "proper_kpc",
                         "parent_count", "cdm_fine_mass_equivalents"))
        for target in collect_distances():
            group = target["group"]
            center = target["center"]["center_method"]
            key = group, center
            assert key not in seen
            seen.add(key)
            ref = previous[key]
            dist = np.sort(np.concatenate(target["distances"]))
            assert len(dist) == int(ref["parent_inside"]) and target["missing"] == 0
            assert dist[target["rank"] - 1] == float(ref["mass_equivalent_radius_kpc"])
            anchor = anchors[group]
            source, rr = radii[anchor]
            assert max(rr) < float(ref["r200_kpc"])
            for radius, count in zip(rr, np.searchsorted(dist, rr, side="right")):
                writer.writerow((group, anchor, source, center, radius, count, count * target["fine"]))
    assert seen == set(previous) and len(seen) == 30


if __name__ == "__main__":
    main()
