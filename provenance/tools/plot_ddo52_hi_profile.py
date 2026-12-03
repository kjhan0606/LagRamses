"""Compare published DDO 52 H I profiles using only radius and surface density."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ngc2403_radial_contrast import contrast_weights


RINGS = Path(__file__).resolve().parents[1] / "results/rar_feature_sample_20261203/ddo52_rings.csv"
PROFILES = ("DDO52_NA_X0_P_R.FITS", "DDO52_R_X0_P_R.FITS")
LABELS = ("Natural", "Robust", "Iorio et al.")
COLORS = ("#24648b", "#ba5623", "#222222")
MARKERS = ("o", "^", "s")


def read_profiles(archive):
    if sha256(archive.read_bytes()).hexdigest() != "d4c456c65801f65742a6c5b2b377cbd7c05b30db1acca75523554d0b98ce2285":
        raise ValueError("Unexpected Iorio archive")
    with ZipFile(archive) as z, z.open("finalrot/ddo52_onlinetab.txt") as member:
        radius, iorio, spread = np.loadtxt(member, usecols=(0, 10, 11), unpack=True)
    np.testing.assert_array_equal(radius, np.arange(9, 109, 9))
    with RINGS.open() as f:
        rows = list(csv.DictReader(f))
    densities = []
    for name in PROFILES:
        selected = [r for r in rows if r["map"] == name]
        np.testing.assert_array_equal([float(r["radius_arcsec"]) for r in selected], radius)
        densities.append([float(r["sigma_hi_msun_pc2"]) for r in selected])
    density = np.array([*densities, iorio])
    if not np.isfinite(density).all() or not np.all(density > 0) or not np.all((spread > 0) & (spread < iorio)):
        raise ValueError("Expected positive densities and finite log bounds")
    return radius, density, spread


def measure(radius, density, spread):
    keep = (radius >= 36) & (radius <= 108)
    r, sigma, err = radius[keep], density[-1, keep], spread[keep]
    slope = np.log(sigma[-1]/sigma[0])/np.log(r[-1]/r[0])
    power_law = sigma[0]*(r/r[0])**slope
    residual = np.abs(sigma-power_law)/err
    worst = np.argmax(residual)
    report = dict(power_law_slope=float(slope), power_law_radii_arcsec=r.tolist(),
                  power_law_sigma_msun_pc2=power_law.tolist(), max_absolute_residual_over_spread=float(residual[worst]),
                  max_residual_radius_arcsec=float(r[worst]), triplets=[])
    for half_width in (9, 18, 36):
        angles = np.array([72-half_width, 72, 72+half_width])
        idx = np.searchsorted(radius, angles)
        np.testing.assert_array_equal(radius[idx], angles)
        _, (weight,) = contrast_weights(np.log10(angles), 1)
        central = np.log10(density[:, idx]) @ weight
        limits = [float(np.log10(density[-1, idx] + sign*np.sign(weight)*spread[idx]) @ weight)
                  for sign in (-1, 1)]
        report["triplets"].append(dict(radii_arcsec=angles.tolist(), contrast_dex=dict(zip(LABELS, central)),
                                       iorio_ringwise_bounds_dex=limits))
    return report


def draw(radius, density, spread, report, output):
    plt.rcParams.update({"font.family": "serif", "font.size": 11, "mathtext.fontset": "stix", "pdf.fonttype": 42})
    fig, (profile, contrast) = plt.subplots(1, 2, figsize=(6.25, 3.05), gridspec_kw={"width_ratios": [1.45, 1]})
    fig.subplots_adjust(left=.10, right=.985, top=.98, bottom=.19, wspace=.39)
    for i, (label, color, marker) in enumerate(zip(LABELS, COLORS, MARKERS)):
        profile.errorbar(radius, density[i], yerr=spread if i==2 else None, label=label, color=color,
                         marker=marker, ms=3.3, linestyle="-" if i<2 else "none", lw=1.2, elinewidth=.8, capsize=2)
        values = np.array([rec["contrast_dex"][label] for rec in report["triplets"]])
        limits = np.array([rec["iorio_ringwise_bounds_dex"] for rec in report["triplets"]]).T
        errors = np.abs(limits-values) if i==2 else None
        contrast.errorbar(np.arange(3)+.10*(i-1), values, yerr=errors, fmt=marker, color=color, ms=4.5,
                          lw=1., capsize=3)
    r = np.linspace(36, 108)
    profile.plot(r, report["power_law_sigma_msun_pc2"][0]*(r/36)**report["power_law_slope"],
                 "--", color=".42", label="Endpoint power law", lw=1.1)
    profile.set(xlim=(0, 116), ylim=(0, 5.7), xticks=[9, 36, 72, 108], xlabel=r"Radius (arcsec)",
                ylabel=r"$\Sigma_{\rm HI}$ ($M_\odot\ {\rm pc}^{-2}$)")
    profile.legend(loc="upper right", frameon=False, ncol=1, labelspacing=.12, borderpad=.12,
                   handlelength=1.2, handletextpad=.35, fontsize=10.5)
    contrast.axhline(0., color=".55", lw=.8, zorder=0)
    contrast.set(xlim=(-.4, 2.4), xticks=[0, 1, 2], xticklabels=["9", "18", "36"],
                 xlabel=r"Offset from $72''$ (arcsec)", ylabel=r"$C_\Sigma$ (dex)")
    for ax in (profile, contrast):
        ax.tick_params(direction="in", top=True, right=True)
    fig.savefig(output)
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("figure", type=Path)
    args = cli.parse_args()
    r, densities, scatter = read_profiles(args.archive)
    summary = measure(r, densities, scatter)
    draw(r, densities, scatter, summary, args.figure)
    print(json.dumps(summary, indent=2, allow_nan=False))
