"""Check fixed-pair contrasts independently, then summarize by galaxy, mesh and beam."""
import csv
import json
import numpy as np


def read(host, name):
    with open(host+"_"+name+".csv") as f:
        return list(csv.DictReader(f))


results = []
for host in ("m11c", "m11v"):
    with open(host+"_summary.json") as f:
        summary = json.load(f)
    assert summary["host"] == "mhd_"+host
    rows = read(host, "fixed")
    directions = read(host, "velocity")
    pairs = read(host, "choices")
    flags = read(host, "support")
    assert len(flags) == len(directions) == 16
    for row in pairs:
        accept = max(abs(float(row[c])) for c in ("fine", "middle", "wide")) <= .03
        assert float(row["b"])-float(row["a"]) >= 2 and accept == bool(int(row["selected"]))
    assert sum(int(row["selected"]) for row in pairs) == summary["pairs"]
    assert sum(int(row["selected"])*int(row["outer"]) for row in pairs) == summary["outer_pairs"]
    fields = read(host, "fields")
    for n in (512, 256, 384):
        grid = [r for r in rows if int(r["n"]) == n]
        flat, = [r for r in grid if r["angle"] == "-1"]
        g = {float(r["R"]): r for r in fields if int(r["n"]) == n}
        a, b = np.array([[7.75, 7.75, 8.25], [9.75, 10.25, 10.25]])
        design = np.log10(b/a)[:, None]
        contrasts = []
        for key in ("total", "Q"):
            ratio = [np.log10(float(g[j][key])/float(g[i][key])) for i,j in zip(a,b)]
            beta = np.linalg.lstsq(design, ratio, rcond=None)[0][0]
            np.testing.assert_allclose(beta, float(flat["slope_"+key]), atol=1.e-12)
            contrasts.append(np.array(ratio)-beta*design[:, 0])
        np.testing.assert_allclose(np.linalg.norm(contrasts[0]-contrasts[1])/np.sqrt(3),
                                   float(flat["residual"]), atol=1.e-12)
        for beam in (1, 2):
            sel = [r for r in grid if int(r["beam"]) == beam]
            assert len(sel) == sum(int(r["valid"]) for r in flags if int(r["beam"]) == beam)
            vel = [r for r in directions if float(r["beam"]) == beam]
            assert len(vel) == 8 and sum(int(r["regular"]) for r in vel) == summary[str(beam)]["regular"]
            for group in ("supported", "regular"):
                chosen = [r for r in sel if group=="supported" or int(r["regular"])]
                row = dict(host=host, n=n, beam=beam, group=group, count=len(chosen),
                           min_residual=min(float(r["residual"]) for r in vel),
                           max_residual=max(float(r["residual"]) for r in vel))
                for k in ("slope_total", "slope_Q", "slope_gas", "gap", "residual", "residual_fraction",
                          "gas_total", "gas_Q", "gas_residual_total", "gas_residual_Q"):
                    row[k] = np.median([float(r[k]) for r in chosen]) if chosen else ""
                results.append(row)
with open("comparison.csv", "x", newline="") as f:
    w = csv.DictWriter(f, list(results[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(results)
print("FIRE_MHD_COMPARE_VERIFIED")
