"""Compare the exterior Newtonian acceleration with the tidal axes in G451."""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

import g451_env as env
import g451_tides as tides
from g451_envnext import read_table

STAGES = ("epoch", "resume", "extend", "step621")
SOURCES = (("l", "gas"), ("l", "total"), ("q", "gas"))
SITES = ("434", "451", "470", "487", "503", "1059", "q_parent")


def axes(field, tensor):
    """Return acute angles. A repeated eigenvalue has no preferred eigenvector."""
    norm = np.linalg.norm(tensor)
    assert norm > 0 and np.linalg.norm(field) > 0
    unit = field / np.linalg.norm(field)
    matrix = tensor / norm
    np.testing.assert_allclose(matrix, matrix.T, atol=1.e-13, rtol=0)
    np.testing.assert_allclose(np.trace(matrix), 0., atol=1.e-11)
    values, directions = np.linalg.eigh(matrix)
    gaps = np.diff(values)
    if min(gaps) < 1.e-10:
        raise ValueError("Degenerate principal axes")
    weight = np.abs(directions.T @ unit)
    np.testing.assert_allclose(weight @ weight, 1., atol=1.e-12, rtol=0)
    angles = np.degrees(np.arccos(np.clip(weight, 0., 1.)))
    # The transverse shear is well-defined even when the choice of axis is sensitive.
    projected = np.linalg.norm(np.cross(unit, matrix @ unit))
    variance = (weight**2 @ values**2) - (weight**2 @ values)**2
    np.testing.assert_allclose(projected**2, variance, atol=1.e-14, rtol=1.e-11)
    return angles, gaps, projected


def tests():
    tides.test()
    matrix = np.diag([-3., 1., 2.])
    field = np.array([0., 1., np.sqrt(3.)])
    a, gaps, transverse = axes(field, matrix)
    np.testing.assert_allclose(a, [90., 60., 30.], atol=1.e-10)
    np.testing.assert_allclose(gaps, np.array([4., 1.])/np.sqrt(14))
    np.testing.assert_allclose(transverse, np.sqrt(3./14)/4)
    r, _ = np.linalg.qr(np.array([[1., 4., 2.], [-2., 1., 3.], [3., 2., 1.]]))
    b, other, rotated = axes(-r @ field, 2.*r @ matrix @ r.T)
    np.testing.assert_allclose(b, a, atol=1.e-10)
    np.testing.assert_allclose(other, gaps)
    np.testing.assert_allclose(rotated, transverse)
    try:
        axes(field, np.diag([-2., 1., 1.]))
    except ValueError:
        return
    raise AssertionError("Repeated stretching eigenvalue accepted")


def key(row):
    return tuple(row[k] for k in ("stage", "model", "source", "site", "cut_cells"))


def indexed(rows):
    table = {key(row): row for row in rows}
    assert len(rows) == len(table)
    return table


def derive(row):
    g = np.array([row["g"+i] for i in "xyz"])
    t = np.zeros((3, 3))
    for i, j in zip(*np.triu_indices(3)):
        t[i,j] = t[j,i] = row["T"+"xyz"[i]+"xyz"[j]+"_Myr2"]
    a, gaps, transverse = axes(g, t)
    np.testing.assert_allclose(np.linalg.norm(g), row["strength"], rtol=1.e-11)
    np.testing.assert_allclose(np.linalg.norm(t), row["tidal_norm_Myr2"], rtol=1.e-11)
    np.testing.assert_allclose(np.cos(np.radians(a[2])), row["abs_cos_stretch"], atol=1.e-11, rtol=0)
    return dict(stage=row["stage"], z=row["z"], model=row["model"], source=row["source"],
                site=row["site"], cut_cells=int(row["cut_cells"]), cut_kpc=row["cut_kpc"],
                aperture_kpc=row["aperture_kpc"], compress_deg=a[0], middle_deg=a[1],
                stretch_deg=a[2], nearest_deg=min(a), lower_gap_norm=gaps[0],
                upper_gap_norm=gaps[1], transverse_norm=transverse,
                outer_rms_over_inner=row["rms_ext_over_int"],
                residual_over_inner=row["after_shear_over_internal_rms"])


def figure(records):
    fig, axs = plt.subplots(1, 2, figsize=(7.25, 3.35), sharey=True)
    fig.subplots_adjust(left=.094, right=.983, bottom=.195, top=.77, wspace=.12)
    for (model, source), label, marker, color in zip(
            SOURCES, ("ΛCDM gas", "ΛCDM gas + CDM", "QUMOND gas"),
            ("o", "^", "s"), ("#175aa2", "#117363", "#bc4513")):
        options = dict(label=label, color=color, marker=marker, linewidth=1.5,
                       markersize=5, markeredgewidth=.6, markeredgecolor="white")
        for ax, keys in zip(axs, ([(stage, 8) for stage in STAGES],
                                  [("step621", cut) for cut in env.CUTS])):
            rows = [records[stage, model, source, "451", cut] for stage, cut in keys]
            x = [r["z" if ax is axs[0] else "cut_kpc"] for r in rows]
            ax.plot(x, [r["stretch_deg"] for r in rows], **options)
    for ax, title in zip(axs, ("a   G451 at a fixed comoving cut", "b   G451 at redshift 48.98")):
        ax.set_title(title, fontsize=9, loc="left", fontweight="bold", pad=7)
        ax.set_axisbelow(True)
        ax.set_ylim(-2, 92)
        ax.set_yticks(np.arange(0, 91, 15))
        ax.grid(axis="y", color=".88", linewidth=.65)
        ax.tick_params(labelsize=8, direction="in")
    axs[0].set_ylabel("Angle to the stretching axis (deg)", fontsize=9)
    axs[0].set_xticks([85, 75, 65, 55, 45])
    axs[0].set_xlim(87, 45)
    axs[0].set_xlabel("Redshift", fontsize=9)
    axs[1].set_xticks(x, [f"{v:.2f}" for v in x])
    axs[1].set_xlim(9, 49)
    axs[1].set_xlabel("Source exclusion radius (proper kpc)", fontsize=9)
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=3,
               fontsize=8.5, frameon=False, bbox_to_anchor=(.53, 1.003))
    fig.savefig("angles.pdf", metadata={"CreationDate": None})
    fig.savefig("angles.png", dpi=180)
    plt.close(fig)


def main():
    tests()
    stage = STAGES[-1]
    path = Path(Path("latest.txt").read_text().strip())
    sites = {k: np.asarray(v) for k, v in env.read("archive.json")["centres"].items()}
    assert set(sites) == set(SITES)
    refs = env.read("measurements.json")["fixed_sites"]["expansion"]
    np.testing.assert_allclose(refs["l"]["aexp"], refs["q"]["aexp"], rtol=1.e-11, atol=0)
    assert refs["l"]["step"] == 772 and refs["q"]["step"] == 621
    rows, checks, added = [], [], []
    env.sample(stage, "l", path, sites, env.kernels(), {"epochs": {stage: refs}}, rows, checks,
               new_lcdm=True, observe=lambda *args: added.append(tides.measure(*args)))
    assert len(rows) == len(added) == 42 and len(checks) == 6
    all_rows = read_table("earlier.csv") + added
    table = indexed(all_rows)
    assert set(table) == {(s, m, src, label, cut) for s in STAGES for m, src in SOURCES
                          for label in SITES for cut in env.CUTS}
    # Verify all vector components, radii and scalar diagnostics at output 4.
    current = indexed(read_table("fields.csv"))
    assert set(current) == {k for k in table if k[0] == stage}
    for k, expected in current.items():
        for name, value in expected.items():
            if not isinstance(value, str):
                np.testing.assert_allclose(table[k][name], value, atol=1.e-13, rtol=1.e-10)
    derived = [derive(r) for r in all_rows]
    records = indexed(derived)
    env.write("lcdm_tides.csv", added)
    env.write("checks.csv", checks)
    env.write("axes.csv", derived)
    figure(records)
    for m, src in SOURCES:
        for cut in env.CUTS:
            print(records[stage, m, src, "451", cut], flush=True)


if __name__ == "__main__":
    main()
