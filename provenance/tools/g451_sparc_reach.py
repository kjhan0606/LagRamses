"""Coverage of declining SPARC rotation-curve branches at fixed outer radii."""
import json
from pathlib import Path

from g451_sparc import RANGE, read_points, reference_grid

RADII = (4., 8., 12., 16., 20.87)


def coverage(points, sources, reference, radii=RADII):
    """Both bracketing measurements must be inside the aperture, even at the boundary."""
    if tuple(sorted(set(radii))) != tuple(radii) or not radii or radii[-1] != RANGE[1]:
        raise ValueError("Apertures must increase through the full comparison radius")
    rows, seen, common = [], {}, {}
    for r in radii:
        # Keep the original row indices. A removed row can never join two branches.
        grid = reference_grid([p for p in points if p.radius <= r], sources)
        if r == RANGE[1] and grid["intervals"] != reference["intervals"]:
            raise ValueError("The outer aperture must reproduce the original sample")
        for i, interval in enumerate(grid["intervals"]):
            strict = set(interval["strict_rows"])
            paired = set(interval["paired_rows"])
            if not (seen.get(i, set()) <= strict and common.get(i, set()) <= paired <= strict):
                raise ValueError("Coverage decreased as the aperture grew")
            new = sorted(strict - seen.get(i, set()))
            seen[i], common[i] = strict, paired
            rows.append(dict(radius_kpc=r, log_gbar=interval["log_gbar"],
                             galaxies=len(strict), common_ml=len(paired), added=new,
                             change_dex=interval["strict"]["outer_minus_inner_dex"]))
    return rows


if __name__ == "__main__":
    original = json.loads(Path("reference.json").read_text())
    rows = coverage(*read_points(Path.cwd()), original)
    Path("coverage.json").write_text(json.dumps(rows, allow_nan=False, indent=2)+"\n")
    with Path("coverage.tsv").open("x") as out:
        print("R_kpc", "log_low", "log_high", "galaxies", "common_ml", "new", sep="\t", file=out)
        for row in rows:
            lo, _, hi = row["log_gbar"]
            print(row["radius_kpc"], lo, hi, row["galaxies"], row["common_ml"],
                  len(row["added"]), sep="\t", file=out)
