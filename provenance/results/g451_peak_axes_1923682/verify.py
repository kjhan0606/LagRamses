"""Validate the G451 QUMOND geometry table and print changes in outward magnitude."""

import csv
import json
from math import isclose
from pathlib import Path
import sys


def require(condition, info):
    if not condition:
        raise ValueError(info)


def same(a, b):
    require(isclose(a, b, rel_tol=1.e-10, abs_tol=1.e-26), (a, b))


def check_site(doc, site):
    epochs = ("earlier", "later")
    fields = [doc["measurements"][k][site] for k in epochs]
    changes = doc["changes"][site]
    for i, (r, row) in enumerate(zip([1, 2, 4, 8, 12, 16], changes, strict=True)):
        require(row["radius_kpc"] == r, "radius")
        cells = [block[k][i] for block in fields for k in epochs]
        require(all(c["radius_kpc"] == r for c in cells), "misaligned radii")
        resolved = all(c["centre_hits"] == 0 and 2*c["max_leaf_kpc"] <= r for c in cells)
        require(resolved == row["resolved"], "resolution")
        for offset, change in enumerate([row["median_256"], *row["offsets_64"]], -1):
            def read(entry):
                return entry["median_256"] if offset < 0 else entry["medians_64"][offset]

            rings = [[read(block[c][i][j]) for c in epochs for j in epochs] for block in fields]
            x, y = rings
            same(y[0]-x[0], change["fixed_earlier"])
            same(y[3]-x[3], change["fixed_later"])
            same(y[3]-x[0], change["reselected"])
            for g, name in zip(rings, epochs, strict=True):
                part = change["at_"+name]
                same(g[2]-g[0], part["centre_at_old_axis"])
                same(g[3]-g[1], part["centre_at_new_axis"])
                same(g[1]-g[0], part["axis_at_old_centre"])
                same(g[3]-g[2], part["axis_at_new_centre"])
                same(.5*((g[2]+g[3])-(g[0]+g[1])), part["centre"])
                same(.5*((g[1]+g[3])-(g[0]+g[2])), part["axis"])
                same(g[3]+g[0]-g[1]-g[2], part["interaction"])
                same(part["axis"]+part["centre"], g[3]-g[0])
                if site == "full":
                    same(g[0], g[2])
                    same(g[1], g[3])
            if r < 8 or site != "tag":
                continue
            require(resolved and max(x+y) < 0, "expected resolved outward medians")
            scale = 100/x[0]
            effect = change["at_later"]
            result = dict(radius_kpc=r, azimuths=256 if offset < 0 else 64, phase_index=offset,
                          initial_outward=-x[0], fixed_outward=-y[0], new_outward=-y[3],
                          fixed=scale*change["fixed_earlier"], total=scale*change["reselected"])
            for key in ("centre", "axis", "centre_at_old_axis", "centre_at_new_axis",
                        "axis_at_old_centre", "axis_at_new_centre", "interaction"):
                result[key] = scale*effect[key]
            same(result["total"], result["fixed"]+result["centre"]+result["axis"])
            result["centre_share"] = 100*effect["centre"]/(y[3]-y[0])
            for key in ("mean_288", "mean_1152"):
                a, _, b, c = [cell[key] for cell in cells]
                require(max(a, b, c) < 0, "expected outward averages")
                result[key+"_fixed"] = 100*(b/a-1)
                result[key+"_new"] = 100*(c/a-1)
            yield result


if __name__ == "__main__":
    doc = json.loads((Path(__file__).parent/"axes.json").read_text())
    require(doc["model"] == "q" and doc["steps"] == [621, 779], "wrong epoch or gravity")
    require(not list(check_site(doc, "full")), "selection")
    rows = list(check_site(doc, "tag"))
    require(len(rows) == 15, "expected three radii and five angular samples")
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
