"""Compare level-dependent cell diagonals with rotation-curve ring separations at z=0."""
import configparser
import csv
import json
import math
from pathlib import Path
import re
import statistics


def read_csv(name):
    with open(name, newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(name, rows):
    with open(name, "x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_geometry():
    runs = []
    for line in Path("runs.txt").read_text().splitlines():
        path = Path(line)
        cfg = configparser.ConfigParser()
        group = path.name.split("_")[0]
        cfg.read(f"{group}.conf")
        nml = (path/"effective.nml").read_text()
        scalar = lambda key: re.search(rf"^\s*{key}\s*=\s*([\d.]+)\s*$", nml, re.M | re.I)[1]
        ic = cfg["setup"]
        cap = int(scalar("levelmax"))
        h0 = cfg["cosmology"].getfloat("H0")
        assert abs(float(scalar("h0")) - h0) < .00001
        box_kpc = ic.getfloat("boxlength") * 100000 / h0
        log = (path/"rank_0.log").read_text()
        levels = [int(level) for level, count in re.findall(r"Level\s+(\d+) has\s+(\d+) grids", log)
                  if int(count) > 0]
        assert levels and max(levels) <= cap
        runs.append(dict(run=path.name, configured_cap=cap, max_reported_level=max(levels),
                         ic_finest=ic.getint("levelmax"), box_kpc_at_z0=box_kpc))
    assert len(runs) == 6
    write_csv("run_geometry.csv", runs)
    box, = {r["box_kpc_at_z0"] for r in runs}
    cap, = {r["configured_cap"] for r in runs}
    return box, cap


def main():
    box, cap = run_geometry()
    catalogs = {}
    for row in read_csv("rings.csv"):
        catalogs.setdefault(row["anchor"], set()).add(float(row["radius_kpc"]))
    all_names = set(catalogs)
    assert all_names == {"NGC2403", "NGC7793", "DDO47", "NGC1744"}
    catalogs["NGC2403_pilot"] = {float(r["radius_kpc"]) for r in read_csv("ngc2403.csv")}
    catalogs["NGC7793_pilot"] = {r["sparc_radius_kpc"] for r in
                                  json.loads(Path("ngc7793.json").read_text())["crosswalk"]
                                  if r["used_in_compiled_pilot"]}
    for name, count in (("NGC2403", 64), ("NGC7793", 25)):
        assert len(catalogs[name+"_pilot"]) == count and catalogs[name+"_pilot"] <= catalogs[name]
    pairs, summary = [], []
    for name, radii in catalogs.items():
        ordered = sorted(radii)
        gaps = []
        required = []
        for lo, hi in zip(ordered[:-1], ordered[1:], strict=True):
            gap = hi - lo
            # Strict inequality avoids a convention for points on cell faces.
            level = math.floor(math.log2(math.sqrt(3)*box/gap)) + 1
            assert math.sqrt(3)*box/2**level < gap <= math.sqrt(3)*box/2**(level-1)
            gaps.append(gap)
            required.append(level)
            pairs.append(dict(sample=name, inner_kpc=lo, outer_kpc=hi, gap_kpc=gap,
                              sufficient_level=level))
        for level in range(min(required), max(cap, max(required))+1):
            dx = box/2**level
            summary.append(dict(sample=name, level=level, cell_width_pc=1000*dx, gap_min_kpc=min(gaps),
                                gap_median_kpc=statistics.median(gaps), pairs=len(gaps),
                                pairs_separated_by_cell_diagonal=sum(g > math.sqrt(3)*dx for g in gaps)))
    write_csv("pairs.csv", pairs)
    write_csv("summary.csv", summary)


if __name__ == "__main__":
    main()
