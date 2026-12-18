"""Change in gas contrast inside R relative to 2R on a common periodic grid."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, irfftn

from g434_matched_density import snapshot_density
from g434_matched_thermal import N, refmap


def sphere(r, u, samples):
    # Cell-centred aperture. Integrate lengths in z at x,y subcell midpoints.
    w = np.zeros((len(u),)*3)
    xy = (u[:, None] + (np.arange(samples)+.5)/samples-.5)**2
    for x2 in xy.T:
        for y2 in xy.T:
            z = np.sqrt(np.maximum(r*r-x2[:, None]-y2, 0))[..., None]
            w += np.maximum(0, np.minimum(z, u+.5)-np.maximum(-z, u-.5))
    w /= samples**2
    err = w.sum()/(4*np.pi*r**3/3)-1
    assert abs(err) < .01
    return w/w.sum(), err


def rms(x):
    return np.sqrt(np.mean(x*x))


def statistics(q, n):
    a, b = rms(q), rms(n)
    return dict(q_rms=a, comparison_rms=b, ratio=a/b, difference_rms=rms(q-n),
                correlation=np.mean(q*n)/(a*b), opposite_fraction=np.mean(q*n < 0))


interval = sys.argv[1]
epochs = (.01046884562391525, .01151114804179476, .01501900754072518)
lcdm = interval == "early_lcdm"
uniform = interval == "early_uniform"
expected = dict(early_uniform=epochs[:2], early=epochs[:2], early_lcdm=epochs[:2], late=epochs[1:])[interval]
mask, geometry = refmap(Path("mask"))
if lcdm:
    other, registration = refmap(Path("lmask"))
    np.testing.assert_array_equal(mask, other)
    np.testing.assert_array_equal(geometry, registration)
mask = mask.astype(bool)
assert mask.sum() == 15116 and N == 256
reference = np.loadtxt("direct.tsv")
report = dict(interval=interval, mask_cells=int(mask.sum()), grid=N)
changes, modes = [], []
for i, model in enumerate(("Q","U" if uniform else "L" if lcdm else "N")):
    start, a = snapshot_density(sys.argv[2+2*i])
    end, b = snapshot_density(sys.argv[3+2*i])
    np.testing.assert_allclose([a["aexp"], b["aexp"]], expected, rtol=1e-11, atol=0)
    for key in ("omega_m","omega_b","h0","boxlen_ini","gas_mass_code"):
        np.testing.assert_allclose(a[key], b[key], rtol=1e-10, atol=0)
        if i and not lcdm:
            np.testing.assert_allclose(a[key], report["Q"]["start"][key], rtol=1e-10, atol=0)
    np.testing.assert_allclose([a["omega_m"], a["omega_b"], a["boxlen_ini"], a["h0"]],
                               [.315 if model == "L" else .0493017,.0493017,25.,67.36], rtol=1e-6)
    ratio = b["gas_mass_code"]/a["gas_mass_code"]
    growth = ratio*(1+end[mask].mean())/(1+start[mask].mean())-1
    if model == "U":
        headers = json.loads(Path("gravity.json").read_text())["snapshots"]
        for h, reference_h in zip((a,b),headers):
            for key in h:
                np.testing.assert_allclose(h[key],reference_h[key],atol=0,rtol=1e-12)
    elif interval != "late":
        np.testing.assert_allclose(growth, reference[0,8 if model == "L" else 6+i], atol=2e-14, rtol=1e-9)
    elif not i:
        np.testing.assert_allclose(growth, np.loadtxt("later.tsv")[0,4], atol=2e-14, rtol=1e-9)
    report[model] = dict(start=a, end=b, mask_growth=growth)
    changes.append(end-start)
    modes.append(rfftn(changes[-1], workers=2))
    del start, end

rows = []
for mass in (1e9,1e10,1e11):
    radius = (3*mass*.6736/(4*np.pi*2.77536627e11*.0493017))**(1/3)
    r = radius*N/25.
    m = int(np.ceil(2*r+.5))
    u = np.arange(-m,m+1)
    for samples in (4,8):
        inner, ei = sphere(r,u,samples)
        outer, eo = sphere(2*r,u,samples)
        kernel = inner-outer
        grid = np.zeros(mask.shape)
        grid[np.ix_(u,u,u)] = kernel
        w = rfftn(grid, workers=2)
        assert abs(w[0,0,0]) < 1e-13
        w[0,0,0] = 0
        fields = []
        for delta, f in zip(changes,modes):
            x = irfftn(f*w.conj(), workers=2)
            for pos in reference[:16,:3].astype(int):
                sub = delta[np.ix_(*[(p+u)%N for p in pos])]
                np.testing.assert_allclose(x[tuple(pos)], np.sum(sub*kernel), atol=1e-15, rtol=1e-11)
            fields.append(x)
        diff = (modes[0]-modes[1])*w.conj()
        low = 2*sum(abs(diff[t])**2 for t in [(1,0,0),(0,1,0),(0,0,1)])/N**6
        full = statistics(*fields)
        fraction = low/full["difference_rms"]**2
        assert 0 <= fraction <= 1
        for region, values in (("box",fields),("mask_centres",[x[mask] for x in fields])):
            rows.append(dict(mass_msun=mass, radius_mpc_h=radius, radius_cells=r,
                             samples=samples, region=region, volume_error_R=ei, volume_error_2R=eo,
                             **statistics(*values), box_fundamental_variance_fraction=fraction))
        if samples == 8:
            # All cells with nonzero intersection, including tiny corner slivers.
            edge = np.maximum(abs(u)-.5, 0)**2
            support = edge[:,None,None]+edge[None,:,None]+edge < (2*r)**2
            grid[np.ix_(u,u,u)] = support
            count = irfftn(rfftn(mask.astype(float), workers=2)*rfftn(grid, workers=2), workers=2)
            np.testing.assert_allclose(count, np.rint(count), atol=1e-7, rtol=0)
            count = np.rint(count).astype(int)
            assert count.min() >= 0 and count.max() <= support.sum()
            total = 0
            regions = report.setdefault("regions", {})
            for label, select in (("inside", count == support.sum()),
                                  ("edge_in", mask & (count < support.sum())),
                                  ("edge_out", ~mask & (count > 0)),
                                  ("outside", count == 0)):
                size = int(select.sum())
                total += size
                item = dict(cells=size)
                if size:
                    q, n = (x[select] for x in fields)
                    item.update(statistics(q,n))
                    item["fraction_difference_power"] = (size/N**3)*(item["difference_rms"]/full["difference_rms"])**2
                regions.setdefault(str(int(mass)), {})[label] = item
            assert total == N**3
            np.testing.assert_allclose(sum(v.get("fraction_difference_power",0)
                                           for v in regions[str(int(mass))].values()), 1, rtol=1e-11)
        for t in [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1)]:
            w[t] = 0
        short = statistics(*(irfftn(f*w.conj(), workers=2) for f in modes))
        np.testing.assert_allclose(short["difference_rms"]**2+low, full["difference_rms"]**2,
                                   rtol=1e-10, atol=0)
        rows.append(dict(rows[-2], region="box_no_fundamental", **short))
if uniform:
    # Use the same zoom field in both differences and compare like regions.
    baseline = json.loads(Path("force_pair.json").read_text())
    assert baseline["interval"] == "early"
    for mass, regions in report["regions"].items():
        for name, value in regions.items():
            old = baseline["regions"][mass][name]
            assert value["cells"] == old["cells"]
            if value["cells"]:
                np.testing.assert_allclose(value["q_rms"],old["q_rms"],rtol=1e-10,atol=0)
                value["mesh_over_gravity_rms"] = value["difference_rms"]/old["difference_rms"]
    with open("force_pair.csv") as f:
        previous = list(csv.DictReader(f))
    assert len(previous) == len(rows)
    for row, prior in zip(rows,previous):
        for key in ("mass_msun","samples","region"):
            assert str(row[key]) == prior[key]
        np.testing.assert_allclose(row["q_rms"], float(prior["q_rms"]), rtol=1e-10, atol=0)
        row["mesh_over_gravity_rms"] = row["difference_rms"]/float(prior["difference_rms"])
with open("scales.csv","x") as dest:
    writer = csv.DictWriter(dest, fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
report["rows"] = len(rows)
assert all(np.isfinite(v) for row in rows for k,v in row.items() if k != "region")
print(json.dumps(report, indent=2, allow_nan=False))
