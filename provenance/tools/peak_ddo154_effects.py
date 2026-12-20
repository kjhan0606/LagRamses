"""Compare the radial force at a fixed baryonic mass profile across static meshes."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(name):
    return json.loads(Path(name).read_text())


def contrasts(run):
    g = {key: np.array(val) for key, val in run["q_m_s2"].items()}
    h = {key: np.array(val) for key, val in run["cos2_relative_to_disc"].items()}
    out = {}
    for src, ref in (("one", "uniform"), ("pair", "disc")):
        full = "disc_" + src
        residual = g[full] - g[src]
        np.testing.assert_allclose(g["sub_"+src], residual, rtol=1e-12)
        for sub in (False, True):
            num = residual if sub else g[full]
            assert np.all(num > 0) and np.all(g[ref] > 0)
            ratio = np.log10(num/g[ref])
            c2 = h[full] - h[ref] - (h[src] if sub else 0.)
            assert np.isfinite([ratio, c2]).all()
            out[src + ("_sub" if sub else "")] = np.array([ratio, 100*c2])
    return out


fine, geom = load("spacing.json"), load("geometry.json")
assert fine["cases"][0] == geom["cases"][0]
r = np.array(fine["radii_kpc"])
np.testing.assert_array_equal(r, geom["radii_kpc"])
assert len(r) == 12 and np.all(np.diff(r) > 0)
cases = dict(zip(("base", "fine", "edge", "box"), fine["cases"] + geom["cases"][1:], strict=True))
tests = [(250,256,8.5), (125,256,8.5), (250,256,10.5), (250,512,8.5)]
for run, test in zip(cases.values(), tests, strict=True):
    assert (run["dx_pc"], run["box_kpc"], run["edge_parameter_kpc"]) == test
    assert run["max_newtonian_relative_error"] < 1e-4
    np.testing.assert_allclose(run["companion_msun"], cases["base"]["companion_msun"], rtol=1e-9)
    assert run["fine_edge_kpc"] > r[-1]
assert cases["edge"]["fine_edge_kpc"] > cases["base"]["fine_edge_kpc"]
assert cases["box"]["fine_edge_kpc"] == cases["base"]["fine_edge_kpc"]
signal = {key: contrasts(run) for key, run in cases.items()}
summary = dict()
for key, data in signal["fine"].items():
    changes = {k: (np.abs(s[key]-signal["base"][key])).max(axis=1).tolist()
               for k, s in signal.items() if k != "base"}
    spread = np.ptp(np.stack([s[key] for s in signal.values()]), axis=0)
    summary[key] = dict(outer_fine=data[:, -1].tolist(), max_shift_from_base=changes,
                        range_outer=spread[:, -1].tolist(), max_range=spread.max(axis=1).tolist())
info = {name: {k:v for k, v in case.items() if not isinstance(v, dict)} for name, case in cases.items()}
audit = dict(cases=info, radii_kpc=r.tolist(), summary=summary, units=["dex", "percent of isolated mean"])
Path("effects.json").write_text(json.dumps(audit, allow_nan=False, indent=2)+"\n")
with open("effects.csv", "w", newline="") as handle:
    writer = csv.writer(handle, lineterminator="\n")
    writer.writerow(["mesh", "contrast", "radius_kpc", "log10_ratio", "cos2_percent"])
    for run, curves in signal.items():
        for key, data in curves.items():
            writer.writerows((run, key, *row) for row in zip(r, *data, strict=True))

plt.rcParams.update({"font.size": 10, "font.family": "serif", "mathtext.fontset": "stix",
                     "xtick.direction": "in", "ytick.direction": "in", "pdf.fonttype": 42})
fig, axes = plt.subplots(2, 1, figsize=(5.7, 5.9), sharex=True, gridspec_kw={"hspace": 0})
fig.subplots_adjust(left=.16, right=.976, bottom=.10, top=.978)
for j, ax in enumerate(axes):
    ax.tick_params(top=True, right=True)
    ax.axhline(0, color="0.59", lw=.75, zorder=0)
    for key, color, label, marker in (("one", "#00679b", "Single companion", "o"),
                                      ("pair", "#aa4010", "Symmetric pair", "s")):
        for sub in (False, True):
            curve = key + ("_sub" if sub else "")
            all_y = np.array([v[curve][j] for v in signal.values()])
            ax.fill_between(r, all_y.min(axis=0), all_y.max(axis=0), color=color, lw=0, alpha=.21)
            ax.plot(r, signal["fine"][curve][j], color=color, lw=1.35, marker=marker,
                    markersize=3.6, linestyle="--" if sub else "-", mfc="white" if sub else color,
                    label=label if not sub else None)
    ax.set_xlim(1., 8.)
    ax.margins(y=.15)
axes[0].set_ylabel(r"$\Delta\log_{10}\langle g_R\rangle$ (dex)")
axes[1].set_ylabel(r"$\Delta C_2 / \langle g_{R,\rm disc}\rangle$ (%)")
axes[1].set_xlabel(r"$R$ (kpc)")
axes[0].legend(loc="lower left", frameon=False)
from matplotlib.lines import Line2D
axes[1].legend(handles=[Line2D([], [], color=".2", ls=ls, lw=1.3, label=label)
                        for ls, label in [("-", "Combined field"), ("--", "Companion field subtracted")]],
               loc="lower left", frameon=False)
for suffix in ("png", "pdf"):
    fig.savefig("effects."+suffix, dpi=170)
