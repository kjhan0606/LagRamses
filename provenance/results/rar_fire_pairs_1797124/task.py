"""Exploratory within-galaxy differences at similar Newtonian baryonic acceleration."""
import csv
from collections import defaultdict
from itertools import combinations

import numpy as np


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def rms(x):
    return np.sqrt(np.mean(np.asarray(x)**2))


def contrast(x, y, a, b):
    """log10(g_outer/g_inner) for positive streaming or circular speeds."""
    assert x > 0 and y > 0
    return 2*np.log10(y/x) + np.log10(a/b)


np.testing.assert_allclose(contrast(12, 24, 1., 4.), 0., atol=1.e-12)
np.testing.assert_allclose(contrast(2, 3, 1., 2.), contrast(8, 12, 1., 2.))
grid = {(r["halo"], int(r["n"]), float(r["radius"])): float(r["bar"]) for r in read("extended")}
stable = defaultdict(list)
for r in read("force_checks"):
    if int(r["keep"]):
        stable[r["halo"]].append(float(r["R"]))
# Define pairs without looking at velocity, gravity ranking or disc regularity.
pairs = []
for halo, radii in sorted(stable.items()):
    for a, b in combinations(sorted(radii), 2):
        if b-a < 2:
            continue
        ratios = [np.log10(grid[halo, n, b]/grid[halo, n, a]) for n in (512, 256, 384)]
        pairs.append(dict(halo=halo, a=a, b=b, bar=ratios[0], mid=ratios[1], wide=ratios[2],
                          limit=max(abs(x) for x in ratios)))
write("candidates", pairs)

groups = defaultdict(dict)
for row in read("rings"):
    key = row["halo"], float(row["pixel"]), float(row["beam"]), int(row["angle"])
    groups[key][float(row["radius"])] = row
assert len(groups) == 240 and all(len(r) == 20 for r in groups.values())
details, scores = [], []
for (halo, pixel, beam, angle), data in sorted(groups.items()):
    flags = {int(r["regular"]) for r in data.values()}
    assert len(flags) == 1
    view = dict(halo=halo, pixel=pixel, beam=beam, angle=angle, regular=flags.pop())
    matched = []
    for p in pairs:
        if p["halo"] != halo or p["limit"] > .05:
            continue
        a, b = p["a"], p["b"]
        inner, outer = data[a], data[b]
        if not (int(inner["use"]) and int(outer["use"])):
            continue

        def diff(field):
            return contrast(float(inner[field]), float(outer[field]), a, b)

        positive = min(float(inner["fit"]), float(outer["fit"])) > 0
        contrast_fields = ("total", "Q", "raw_total", "raw_Q", "mid_total", "mid_Q", "wide_total", "wide_Q")
        if any(min(float(inner[k]), float(outer[k])) <= 0 for k in contrast_fields):
            raise ValueError((view, a, b))
        case = dict(**view, a=a, b=b, bar=p["bar"], limit=p["limit"], positive=int(positive),
                    gas=diff("fit") if positive else "", **{k:diff(k) for k in contrast_fields})
        details.append(case)
        matched.append(case)
    for tolerance in (.01, .03, .05):
        sample = [t for t in matched if t["limit"] <= tolerance]
        positive = [t for t in sample if t["positive"]]
        result = dict(**view, tolerance=tolerance, supported=len(sample), positive=len(positive))
        # Never discard counter-rotating pairs selectively to assign a ranking.
        valid = len(sample) > 0 and len(sample) == len(positive)
        metrics = ("total", "Q", "raw_total", "raw_Q", "mid_total", "mid_Q", "wide_total", "wide_Q")
        for k in metrics:
            result[k] = rms([t["gas"]-t[k] for t in sample]) if valid else ""
        result["separation"] = rms([t["total"]-t["Q"] for t in sample]) if valid else ""
        scores.append(result)
write("differences", details)
write("scores", scores)

summary = []
for halo, pixel, beam, tol in sorted({(r["halo"], r["pixel"], r["beam"], r["tolerance"]) for r in scores}):
    group = [r for r in scores if (r["halo"], r["pixel"], r["beam"], r["tolerance"]) == (halo, pixel, beam, tol)]
    assert len(group) == 8
    selected = [r for r in group if r["total"] != ""]
    count = sum(p["halo"] == halo and p["limit"] <= tol for p in pairs)
    record = dict(halo=halo, pixel=pixel, beam=beam, tolerance=tol, pairs=count, usable=len(selected),
                  regular=sum(t["regular"] for t in selected))
    for k in ("total", "Q", "separation"):
        record[k] = np.median([r[k] for r in selected]) if selected else ""
    for prefix in ("", "mid_", "wide_", "raw_"):
        record[prefix+"closer_Q"] = sum(t[prefix+"Q"] < t[prefix+"total"] for t in selected)
    summary.append(record)
    if halo == "m11b" and pixel == .05:
        print("m11b", beam, tol, count, len(selected), record["closer_Q"], str(record["total"]) or "NA",
              str(record["Q"]) or "NA")
write("summary", summary)

# Keep the individual physical pairs visible. They can share radii.
table = []
for p in pairs:
    if p["limit"] > .03:
        continue
    for beam in (0., 1., 2.):
        subset = [r for r in details if r["halo"] == p["halo"] and r["a"] == p["a"] and r["b"] == p["b"]
                  and r["pixel"] == .05 and r["beam"] == beam and r["positive"]]
        if not subset:
            continue
        row = dict(**p, beam=beam, n=len(subset))
        for k in ("gas", "total", "Q", "raw_total", "raw_Q"):
            values = [t[k] for t in subset]
            row.update({k:np.median(values), k+"_min":min(values), k+"_max":max(values)})
        row["near_Q"] = sum(abs(t["gas"]-t["total"]) > abs(t["gas"]-t["Q"]) for t in subset)
        table.append(row)
write("pairs", table)
print("FIRE_PAIRS_VERIFIED")
