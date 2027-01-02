"""Display archived measurements of the rms radius and of its 1D projections."""
from pathlib import Path
import csv
import hashlib
import json
import math

HERE = Path(__file__).resolve().parent
CENTRES = {"g451": [126, 126, 127], "q_parent": [190, 234, 38]}
CELLS = {2: 33, 4: 257, 8: 2109}
PAIRS = [
    ("extend", 1899844, "46fbaab9b8312ed6f9b159fddb452e0feaa463e278a31cba7b4f4874380c0e7b"),
    ("step621", 1890162, "d8239a7058deee93b5e74f47ae6826662065c0c215b92cdef99fbc03f6978dd3"),
    ("z39", 1923299, "641009a37d3e2bbc9db00d9771fcf4507cb56884076f22d0b41cf24b097cb345"),
]


def source(folder, name, marker, digest):
    root = HERE.parent / folder
    manifest = "grammar.sha256" if folder.endswith("_1899844") else "artifacts.sha256"
    assert (root / "COMPLETE").read_text().strip() == marker
    assert f"{digest}  {name}" in (root / manifest).read_text().splitlines()
    raw = (root / name).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == digest
    return json.loads(raw)


def close(x, y):
    assert math.isclose(x, y, abs_tol=2e-11, rel_tol=1e-12), (x, y)


def rows():
    first = source("g451_expansion_1884603", "expansion.json", "G451_EXPANSION_VERIFIED",
                   "f0066464c8f97129c47e208ea493d4f29957f7701e8ced2e82292ef795f4590c")
    assert first["centres"] == CENTRES
    epochs = first["epochs"].copy()
    for stage, job, digest in PAIRS:
        pair = source(f"g451_pair_update_{job}", "measurements.json",
                      "G451_PAIR_VERIFIED " + stage, digest)["fixed_sites"]
        assert pair["centres"] == CENTRES
        for model, earlier in epochs.get(stage, {}).items():
            later = pair["expansion"][model]
            close(earlier["aexp"], later["aexp"])
            for name, ref in earlier["sites"].items():
                item = later["sites"][name]
                for key in ("mean_over_cosmic", "proper_over_H", "rms_kpc"):
                    close(item[key], ref[key])
                for x, y in zip(item["principal_proper_over_H"], ref["principal_proper_over_H"], strict=True):
                    close(x, y)
        epochs[stage] = pair["expansion"]
    assert list(epochs) == ["seed", "epoch", "resume", "extend", "step621", "z39"]
    prev = 0.
    for stage, fields in epochs.items():
        assert set(fields) == {"l", "q"}
        a = fields["l"]["aexp"]
        close(a, fields["q"]["aexp"])
        assert prev < a
        prev = a
        for model, data in fields.items():
            close(data["redshift"], 1 / a - 1)
            for site in CENTRES:
                for radius, count in CELLS.items():
                    rec = data["sites"][f"{site}_{radius}"]
                    assert rec["cells"] == count
                    low, mid, high = rec["principal_proper_over_H"]
                    avg = rec["proper_over_H"]
                    assert low <= mid <= high and low - 1e-12 <= avg <= high + 1e-12
                    close(avg, 1 + rec["peculiar_over_H"])
                    close(avg, 1 + rec["fundamental_peculiar_over_H"] + rec["residual_peculiar_over_H"])
                    yield dict(stage=stage, redshift=data["redshift"], model=model, centre=site,
                               R_cells=radius, R_cMpc_h=25 * radius / 256, cells=count,
                               rho_over_mean=rec["mean_over_cosmic"], H_km_s_kpc=data["H_kms_kpc"],
                               D=avg, projected_min=low, projected_mid=mid, projected_max=high)


def extract():
    data = list(rows())
    keys = {(r["stage"], r["model"], r["centre"], r["R_cells"]) for r in data}
    assert len(data) == len(keys) == 72
    with (HERE / "rates.csv").open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=data[0], lineterminator="\n")
        out.writeheader()
        out.writerows(data)
    for key in ("D", "projected_min", "projected_mid", "projected_max"):
        neg = [r for r in data if r[key] < 0]
        print(key, len(neg), "negative values among", len(data), "combinations")
        for r in neg:
            print(r)
    return data


def plot(data):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.linewidth": .78,
                         "xtick.labelsize": 9, "ytick.labelsize": 9, "pdf.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.6), sharex="col", sharey=True)
    fig.subplots_adjust(left=.14, right=.979, bottom=.117, top=.979, wspace=.085, hspace=0)
    styles = [("l", "#155E8E", "o", .115, r"$\Lambda$CDM"),
              ("q", "#BA4D1D", "D", -.115, "QUMOND")]
    for j, (site, title) in enumerate(zip(CENTRES, ["G451", "QUMOND-selected peak"])):
        for i, (stage, epoch) in enumerate([("step621", "48.98"), ("z39", "39")]):
            ax = axes[i, j]
            ax.set_yticks([2, 1, 0], [f"{r*25/256:.3f}" for r in CELLS])
            ax.set_ylim(-.52, 2.82)
            ax.tick_params(which="both", direction="in", top=True, right=True)
            if j == 0:
                ax.set_xticks([.88, .92, .96, 1., 1.04])
                ax.set_xlim(.85, 1.075)
            else:
                ax.set_xticks([0, .25, .50, .75, 1.])
                ax.set_xlim(-.2, 1.15)
                ax.axvspan(-.2, 0, color="#f7e9eb", zorder=0)
                ax.axvline(0, color="#6a4155", lw=.85, zorder=1)
            ax.axvline(1, ls=":", lw=1, c=".36", zorder=1)
            for y in [.5, 1.5]:
                ax.axhline(y, lw=.6, c=".90", zorder=1)
            ax.text(.036, .934, title + fr"   $z={epoch}$", ha="left", va="center",
                    transform=ax.transAxes, fontsize=10,
                    bbox=dict(facecolor="white", pad=.8, edgecolor="none"))
            for model, color, marker, offset, label in styles:
                selected = [r for r in data if (r["centre"],r["stage"],r["model"]) == (site,stage,model)]
                assert len(selected) == 3
                for row in selected:
                    y = 2 - list(CELLS).index(row["R_cells"]) + offset
                    lo, hi = row["projected_min"], row["projected_max"]
                    assert ax.get_xlim()[0] < lo <= hi < ax.get_xlim()[1]
                    ax.plot([lo, hi], [y, y], color=color, lw=1.45, solid_capstyle="butt",
                            marker="|", mew=1.25, ms=6.5, zorder=2)
                    ax.plot(row["D"], y, marker, color=color, ms=5.5, mec="white", mew=.6, zorder=3)
            if i == 1 and j == 0:
                handles = [Line2D([], [], color=s[1], marker=s[2], lw=1.35, ms=5, label=s[4]) for s in styles]
                ax.legend(handles=handles, loc="upper right", frameon=True, edgecolor="none", framealpha=1, fontsize=10,
                          ncol=2, columnspacing=.65, handletextpad=.28, handlelength=1.12,
                          borderaxespad=.35)
    fig.text(.021,.552, r"Comoving radius  ($h^{-1}\,\mathrm{Mpc}$)", rotation=90,
             ha="center", va="center")
    fig.text(.56,.026, r"Expansion rate in units of $H(z)$", ha="center", va="center")
    fig.savefig(HERE / "rates.pdf", metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(HERE / "rates.png", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    plot(extract())
