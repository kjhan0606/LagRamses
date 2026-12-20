"""Matched velocity predictions, and the response to a specified narrow peak."""
import csv
from collections import defaultdict

import numpy as np

SI = 1.e6 / 3.0856775814913673e19


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def key(t):
    return t["halo"], int(t["angle"]), float(t["pixel"]), float(t["beam"])


def rms(x):
    return np.sqrt(np.mean(x*x))


with np.load("response.npz", allow_pickle=False) as f:
    radius, nodes, matrices = f["radii"], f["nodes"], f["matrices"]
np.testing.assert_array_equal(radius, np.arange(.75, 10.5, .5))
np.testing.assert_array_equal(nodes, np.arange(161)/8)
index = read("index")
old = {key(t): t for t in read("comparisons")}
assert len(index) == len(old) == len(matrices) == 240
assert {key(t) for t in index} == set(old)
coverage = {(t["halo"], float(t["R"])): int(t["keep"]) for t in read("force_checks")}
observed = defaultdict(list)
for r in read("projected"):
    observed[key(r)].append(r)
grids = defaultdict(list)
for r in read("extended"):
    grids[r["halo"], int(r["n"])].append(r)
speeds = {}
for (halo, n), rows in grids.items():
    np.testing.assert_array_equal(nodes[1:], [float(r["radius"]) for r in rows])
    forces = np.array([[float(r[k]) for k in ("total", "Q")] for r in rows])
    assert np.min(forces) > 0, (halo, n, forces.min())
    speeds[halo, n] = np.vstack([np.zeros(2), np.sqrt(nodes[1:, None]*forces/SI)])


def measure(data, models):
    t, q = models.T
    a, b = rms(data-t), rms(data-q)
    return dict(total=a, Q=b, gap=b-a, near_Q=int(a>b), separation=rms(q-t))


def delta(values, j):
    return values[j] - (values[j-2] + values[j+2])/2


views, rings, spikes, local = [], [], [], []
for row, M in zip(index, matrices, strict=True):
    halo, angle, pixel, beam = name = key(row)
    ref = old[name]
    shared = dict(halo=halo, angle=angle, pixel=pixel, beam=beam, regular=int(ref["regular"]))
    obs = observed[name]
    np.testing.assert_array_equal(radius, [float(t["R"]) for t in obs])
    good = np.array([coverage[halo, r] and int(t["covered"]) for r, t in zip(radius, obs, strict=True)], bool)
    assert good.sum() == int(ref["rings"])
    # The fit uses one receding side. A model has positive rotation on that side.
    gas = int(ref["direction"]) * np.array([float(t["fit"]) for t in obs])
    raw = speeds[halo, 512][(radius*8).astype(int)]
    fine, middle, wide = [M @ speeds[halo, n] for n in (512, 256, 384)]
    # Compare with the common approximation of flattening the outer rotation curve.
    short = np.column_stack([np.interp(nodes, np.r_[0., radius], np.r_[0., v]) for v in raw.T])
    approx = M @ short
    for j, r in enumerate(radius):
        rings.append(dict(**shared, radius=r, use=int(good[j]), fit=gas[j],
                          raw_total=raw[j, 0], raw_Q=raw[j, 1], total=fine[j, 0], Q=fine[j, 1],
                          mid_total=middle[j, 0], mid_Q=middle[j, 1], wide_total=wide[j, 0], wide_Q=wide[j, 1]))
    if good.sum() < 5:
        assert not int(ref["usable"])
        continue

    def fit(model):
        return measure(gas[good], model[good])

    baseline, result, mid, large, flat = map(fit, (raw, fine, middle, wide, approx))
    for k in ("total", "Q", "gap"):
        np.testing.assert_allclose(baseline[k], float(ref[k]), rtol=0, atol=1.e-7)
    views.append(dict(**shared, n=int(good.sum()), raw_gap=baseline["gap"], raw_Q_closer=baseline["near_Q"],
                      **result, mid_gap=mid["gap"], wide_gap=large["gap"], short_gap=flat["gap"],
                      grid_error=rms((fine-middle)[good]), box_error=rms((wide-middle)[good]),
                      short_error=rms((approx-fine)[good])))

    # A 1 km/s positive Gaussian perturbation. Subtract the unperturbed case
    # by linearity. The radial statistic cancels a locally linear speed trend.
    for j in range(2, len(radius)-2):
        if not good[j-2:j+3].all():
            continue
        r = radius[j]
        anchor = dict(**shared, radius=r)
        for width in (1., 2.):
            perturb = np.exp(-4*np.log(2)*((nodes-r)/width)**2)
            perturb[0] = 0.
            response = M @ perturb
            true = 1.-np.exp(-4*np.log(2)/width**2)
            peak = np.argmax(np.where(good, response, -np.inf))
            spikes.append(dict(**anchor, FWHM=width, amplitude=response[j], offset=radius[peak]-r,
                               fraction=delta(response, j)/true))
        local.append(dict(**anchor, gas=delta(gas, j), total=delta(fine, j)[0], Q=delta(fine, j)[1],
                          mid_total=delta(middle, j)[0], mid_Q=delta(middle, j)[1],
                          wide_total=delta(wide, j)[0], wide_Q=delta(wide, j)[1]))
write("views", views)
write("rings", rings)
write("injections", spikes)
write("local", local)
summaries = []
for halo in ("m11b", "m11h", "m11d", "m11i", "m11e"):
    for pixel in (.05, .1):
        for beam in (0., 1., 2.):
            def select(table):
                return [r for r in table if (r["halo"], r["pixel"], r["beam"]) == (halo, pixel, beam)]

            group = select(views)
            assert len(group) == sum(int(r["usable"]) for r in old.values()
                                     if (r["halo"], float(r["pixel"]), float(r["beam"])) == (halo, pixel, beam))
            if not group:
                continue
            out = dict(halo=halo, pixel=pixel, beam=beam, usable=len(group),
                       regular=sum(r["regular"] for r in group), raw_Q=sum(r["raw_Q_closer"] for r in group),
                       closer_Q=sum(r["near_Q"] for r in group),
                       flips=sum(r["raw_Q_closer"] != r["near_Q"] for r in group),
                       grid_flips=sum((r["mid_gap"] < 0) != r["near_Q"] for r in group),
                       box_flips=sum((r["wide_gap"] < 0) != (r["mid_gap"] < 0) for r in group))
            for k in ("total", "Q", "gap", "separation", "grid_error", "box_error", "short_error"):
                out[k] = np.median([r[k] for r in group])
            out["min_gap"] = min(r["gap"] for r in group)
            out["max_gap"] = max(r["gap"] for r in group)
            # One median over locations within each view, then one over views.
            for width in (1., 2.):
                sub = [r for r in select(spikes) if r["FWHM"] == width]
                for field in ("fraction", "amplitude", "offset"):
                    per_view = []
                    for a in range(0, 360, 45):
                        vals = [t[field] for t in sub if t["angle"] == a]
                        if vals:
                            per_view.append(np.mean(np.abs(vals) > .25) if field == "offset" else np.median(vals))
                    out[field + str(int(width))] = np.median(per_view) if per_view else ""
            summaries.append(out)
            if pixel == .05:
                print(halo, beam, len(group), out["raw_Q"], out["closer_Q"], out["total"], out["Q"])
write("summary", summaries)
print("FIRE_MATCHED_VERIFIED")
