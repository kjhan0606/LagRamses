"""Plot the G451 projected RAR only after a verified four-profile comparison."""
import argparse
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from g451_first_rar_observer import receipt
from g451_l13_history import EPOCHS
from g451_l13_resume_guard import dependent_axes
from g451_sparc import INPUTS
from rar_zoom_matched_rar import G_DAGGER, empirical_log_g

LEVELS = ("l12", "l13")
STYLES = {"l": ("#0a6288", "o", r"$\Lambda$CDM"), "q": ("#b54120", "D", "QUMOND")}


def require(test, message):
    if not test:
        raise ValueError(message)


def band(median, limits):
    """Rows are lower bound, median, upper bound in dex. Columns follow increasing gbar."""
    array = np.array([limits[0], median, limits[1]], dtype=float)
    require(array.shape == (3, 3) and np.isfinite(array).all()
            and (np.diff(array, axis=0) >= -1.e-12).all(), "invalid residual range")
    return array


def local_reference(joint, observed):
    if observed is None:
        return {}
    require(observed["inputs_sha256"] == INPUTS and observed["local_context_only"]
            and observed["percentiles"] == [16, 50, 84]
            and observed["epoch"] == joint["epoch"] and observed["aexp"] == joint["aexp"]
            and observed["joint_status"] == joint["status"], "different SPARC sample or epoch")
    rows = observed["intervals"]
    refs = {row["joint_index"]: row["reference"] for row in rows}
    keys = {i for i, r in enumerate(joint["intervals"]) if r["views"] and r["no_coarse_cdm_enclosed"]}
    require(len(refs) == len(rows) and set(refs) == keys, "missing or repeated SPARC interval")
    return refs


def panels(joint, observed=None):
    """Never join distinct radial branches, viewing inclinations, or initial resolutions."""
    if joint["status"] != "matched_support":
        require(not joint.get("projected_intervals_without_enclosed_coarse_cdm"),
                "support flag conflicts with the number of clean intervals")
        return joint["status"], []
    spin = joint["stellar_spin"]
    dependent = dependent_axes(spin["frames"])
    require(dependent == spin["single_star_dependent_frames"], "different spin counts")
    if dependent:
        return "stellar_axis_depends_on_one_star", []
    halo = joint["lcdm_resolution"]
    require(halo["meets_target"] and halo["count_bounds"][0] >= halo["target"] == 1_000_000
            and all(joint["stellar_centre_matches"][m]["status"] == "matched" for m in STYLES),
            "unverified centres or L13 particle count")
    require(math.isclose(joint["aexp"], EPOCHS[joint["epoch"]], rel_tol=1.e-11), "unmatched epoch")
    refs = local_reference(joint, observed)
    pages = []
    for i, row in enumerate(joint["intervals"]):
        if not row["no_coarse_cdm_enclosed"] or not row["views"]:
            continue
        require(all(row["outer_apertures"][k]["l"]["coarse_cdm_count"] == 0 for k in LEVELS),
                "coarse CDM in a selected aperture")
        lo, hi = row["gbar_bounds_m_s2"]
        require(0 < lo < hi <= G_DAGGER, "invalid low-acceleration interval")
        x = np.linspace(math.log10(lo), math.log10(hi), 3)
        law = empirical_log_g(10.**x)
        n, obs = 0, None
        if i in refs:
            ref = refs[i]
            np.testing.assert_allclose([ref["log_gbar"], ref["empirical_log_g"]], [x, law],
                                       rtol=0, atol=1.e-12)
            n = ref["strict"]["galaxies"]
            require(n == len(ref["strict_rows"]), "different SPARC galaxy counts")
            if n:
                low, med, high = ref["strict"]["residual_dex"]
                obs = band(med, [low, high])
                measured = np.array([r["log_obs"] for r in ref["strict_rows"].values()])
                np.testing.assert_allclose(np.quantile(measured-law, [.16, .5, .84], axis=0),
                                           obs, rtol=0, atol=1.e-12)
        angles = [view["inclination_deg"] for view in row["views"]]
        require(len(angles) == len(set(angles)) and all(0 < a < 90 for a in angles),
                "invalid or repeated inclination")
        for view in row["views"]:
            samples = view["samples"]
            np.testing.assert_allclose([s["gbar_m_s2"] for s in samples], 10.**x, rtol=1.e-12, atol=0)
            tracks = {}
            for k in LEVELS:
                profile = view["projected_residuals"][k]
                tracks[k] = {m: band(profile[m]["fine_median_dex"], profile[m]["view_and_mesh_range_dex"])
                             for m in STYLES}
                difference = [s["q_minus_l_dex"][k] for s in samples]
                delta = band([s["fine_median"] for s in difference],
                             np.array([s["view_and_mesh_range"] for s in difference]).T)
                # The two simulations vary position angle and source grid independently.
                np.testing.assert_allclose(delta, tracks[k]["q"] - tracks[k]["l"][::-1],
                                           rtol=0, atol=1.e-12)
                tracks[k]["delta"] = delta
            pages.append(dict(index=i, inclination=view["inclination_deg"], x=x, law=law,
                              redshift=1/joint["aexp"]-1, tracks=tracks, galaxies=n, obs=obs,
                              segments=row["radial_segments_proper_kpc"]))
    require(pages and len({p["index"] for p in pages}) ==
            joint["projected_intervals_without_enclosed_coarse_cdm"], "missing clean interval")
    return "measured", pages


def points(ax, x, data, colour, symbol, label=None, *, broad=False):
    low, mid, high = data
    size = 6.2 if broad else 4.1
    ax.vlines(x, low, high, color=colour, lw=2.5 if broad else 1., zorder=3)
    ax.plot(x, mid, ls="none", marker=symbol, ms=size, color=colour,
            mfc="white" if broad else colour, mew=1.2, label=label, zorder=4)


def draw(page):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    x, law = page["x"], page["law"]
    fig, axes = plt.subplots(3, 2, figsize=(7.2, 6.35), sharex=True, sharey="row",
                            gridspec_kw=dict(hspace=0, wspace=0, height_ratios=[1.5, 1., .85]))
    fig.subplots_adjust(left=.126, right=.983, top=.983, bottom=.099)
    box = dict(ha="left", va="top", fontsize=10)
    for j, level in enumerate(LEVELS):
        top, mid, bottom = axes[:, j]
        curves = page["tracks"][level]
        top.text(.04, .965, f"G451    {level.upper()}    $z={page['redshift']:.2f}$"
                 + rf"    $i={page['inclination']:g}^\circ$", transform=top.transAxes, **box)
        mid.text(.04, .95, "SPARC   " + (f"$N={page['galaxies']}$   (16–84%)" if page["galaxies"]
                 else "unavailable"), transform=mid.transAxes, **box)
        bottom.text(.04, .94, r"QUMOND minus $\Lambda$CDM", transform=bottom.transAxes, **box)
        for ax, baseline in ((top, law), (mid, np.zeros(3))):
            if ax is top:
                t = np.linspace(x[0], x[-1], 120)
                ax.plot(t, empirical_log_g(10.**t), ls="--", lw=1., c="#20262e", label="Empirical RAR")
            else:
                ax.axhline(0, ls="--", color="#20262e", lw=1.)
            if page["obs"] is not None:
                a, b, c = page["obs"] + baseline
                ax.vlines(x, a, c, color="#d6dade", lw=10, zorder=1)
                ax.plot(x, b, "_", ms=11, mew=1.6, c="#515962", label="SPARC")
            for model, style in STYLES.items():
                points(ax, x, curves[model]+baseline, *style, broad=model == "l")
        bottom.axhline(0, lw=.85, c="#747b83", ls="--")
        points(bottom, x, curves["delta"], "#503e84", "s")
        top.legend(ncol=2, frameon=False, loc="upper left", bbox_to_anchor=(.015, .86),
                   handlelength=1.6, columnspacing=.95, handletextpad=.4, borderaxespad=0)
        for ax in axes[:, j]:
            ax.tick_params(direction="in", right=True, top=True, length=3)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4, prune="both"))
    width = x[-1] - x[0]
    decimals = max(2, 1 - math.floor(math.log10(width)))
    axes[2, 0].set_xlim(x[0]-.17*width, x[-1]+.17*width)
    labels = [f"{v:.{decimals}f}".replace("-", "−") for v in x]
    if decimals > 4:
        # Express close samples as offsets in dex to preserve the three distinct abscissae.
        scale = 10.**math.floor(math.log10(width))
        labels = [f"{(v-x[1])/scale:+.3g}" for v in x]
    axes[2, 0].set_xticks(x, labels)
    axes[0, 0].set_ylabel(r"$\log_{10}\,(g_{\rm proj}\,/\,{\rm m\,s}^{-2})$")
    axes[1, 0].set_ylabel(r"$\Delta_{\rm RAR}$ (dex)")
    axes[2, 0].set_ylabel(r"$\Delta_{\rm Q}-\Delta_{\Lambda}$ (dex)")
    xlabel = r"$\log_{10}\,(g_{\rm bar}\,/\,{\rm m\,s}^{-2})$"
    if decimals > 4:
        xlabel = f"Offset from {xlabel} = {x[1]:.{decimals}f} in units of {scale:g} dex"
    fig.supxlabel(xlabel, y=.013, fontsize=10)
    for ax, margin in zip(axes[:, 0], (.69, .31, .34), strict=True):
        low, high = ax.get_ylim()
        ax.set_ylim(low, high + margin*(high-low))
    return fig


def make_figure(source, output):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    evidence = {}
    _, product = receipt(source, evidence, "G451_JOINT_RAR_VERIFIED measure ready")
    joint = json.loads(product("joint.json"))
    state = product("sparc-status.txt").strip()
    require(state in ("covered_intervals_evaluated", "comparison_failed", "no_clean_common_interval"),
            "unrecognized SPARC status")
    observed = json.loads(product("sparc.json")) if state == "covered_intervals_evaluated" else None
    status, pages = panels(joint, observed)
    summary = dict(status=status, epoch=joint["epoch"], inputs=evidence, sparc=state, pages=[])
    if pages:
        if output.exists():
            raise FileExistsError(output)
        with TemporaryDirectory(dir=output.parent) as temp:
            with mpl.rc_context({"font.size": 10, "pdf.fonttype": 42, "axes.linewidth": .7}), \
                    PdfPages(Path(temp)/"render.pdf", metadata={"CreationDate": None}) as pdf:
                for page in pages:
                    fig = draw(page)
                    try:
                        pdf.savefig(fig)
                    finally:
                        plt.close(fig)
                    summary["pages"].append(dict(joint_index=page["index"], inclination_deg=page["inclination"],
                                                 sparc_galaxies=page["galaxies"], log10_gbar_si=page["x"].tolist(),
                                                 radial_segments_proper_kpc=page["segments"]))
            output.hardlink_to(Path(temp)/"render.pdf")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Verified g451_joint_measure directory")
    parser.add_argument("output", type=Path, help="New PDF to create only for qualifying galaxies")
    args = parser.parse_args()
    print(json.dumps(make_figure(args.source, args.output), indent=2, allow_nan=False))
