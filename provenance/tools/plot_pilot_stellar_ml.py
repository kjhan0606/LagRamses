"""Plot the archived stellar M/L trials and observed speeds for two RAR pilots."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


RESULTS = Path(__file__).resolve().parents[1] / "results"
MODELS = (("vqumond", "qumond", "#b74616", "QUMOND"),
          ("vnfw", "things_kroupa_ml_with_sparc_luminosity", "#17688f", "Baryons + NFW"))
TRACERS = (("Dicaire2008_T3_Halpha_36cm", "halpha", r"H$\alpha$", "o", "#404040"),
           ("CarignanPuche1990_T3_HI_pressure_corrected", "hi", "H I", "D", "#735087"))
STYLES = ((0.5, "--"), (0.7, "-"))


def render(output):
    inner = np.genfromtxt(RESULTS / "ngc2403_external_halo_1324385/rings.csv",
                          names=True, delimiter=",")
    trials = {ml: inner[inner["stellar_ml"] == ml] for ml, _ in STYLES}
    baseline = trials[0.5]
    assert len(baseline) == 64 and np.all(np.diff(baseline["radius_kpc"]) > 0)
    for key in ("radius_kpc", "vobs", "sigma_vobs"):
        np.testing.assert_array_equal(baseline[key], trials[0.7][key])

    folder = RESULTS / "ngc7793_photometric_halo_20261203"
    outer = json.loads((folder / "force_sensitivity.json").read_text())
    with (RESULTS / "ngc7793_rotation_provenance_20261202/primary_curves.csv").open() as table:
        original = {(row["source"], float(row["radius_arcsec"])): row for row in csv.DictReader(table)}
    plt.rcParams.update({"font.family": "serif", "font.size": 11, "mathtext.fontset": "stix",
                         "pdf.fonttype": 42, "axes.linewidth": 0.8})
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.3, 3.2), sharey=True)
    fig.subplots_adjust(left=0.107, right=0.989, bottom=0.17, top=0.985, wspace=0)
    radii = outer["outer_radii_kpc"]
    for ml, style in STYLES:
        trial = trials[ml]
        for column, key, colour, _ in MODELS:
            left.plot(trial["radius_kpc"], trial[column], style, color=colour, lw=1.55)
            speeds = outer["stellar_mass_to_light"][str(ml)][key]["speed_km_s"]
            right.plot(radii, speeds, style, color=colour, lw=1.55)

    sparc = left.errorbar(baseline["radius_kpc"], baseline["vobs"], yerr=baseline["sigma_vobs"],
                          fmt="o", ms=2.6, color="#404040", elinewidth=0.7, lw=0,
                          mfc="white", mew=0.7, zorder=1, label="SPARC")
    tracers = []
    for source, key, label, marker, colour in TRACERS:
        rings = [original[source, angle] for angle in outer["outer_angles_arcsec"]]
        speed = [float(row["velocity_km_s"]) for row in rings]
        np.testing.assert_array_equal(speed, outer["observed_velocity_km_s"][key])
        errors = [float(row["quoted_error_km_s"]) for row in rings]
        tracers.append(right.errorbar(radii, speed, yerr=errors, fmt=marker, color=colour,
                                      mfc="white", ms=4, mew=0.9, capsize=2, elinewidth=0.8,
                                      lw=0, zorder=3, label=label))

    for axis, galaxy in ((left, "NGC 2403"), (right, "NGC 7793")):
        axis.text(0.05, 0.94, galaxy, va="top", transform=axis.transAxes)
        axis.tick_params(direction="in", top=True, right=True)
        axis.set_xlabel(r"$R$ (kpc)")
    left.set_xlim(0, 21.9)
    right.set_xlim(3.95, 7.60)
    left.set_xticks([0, 5, 10, 15, 20])
    right.set_xticks([4.5, 5.5, 6.5, 7.5])
    left.set_ylim(40, 167)
    left.set_yticks([40, 60, 80, 100, 120, 140, 160])
    left.set_ylabel(r"$V$ (km s$^{-1}$)")
    models = [Line2D([], [], color=colour, lw=1.55, label=label)
              for _, _, colour, label in MODELS]
    styles = [Line2D([], [], color="#303030", ls=style, lw=1.55,
                     label=rf"$\Upsilon_\star={ml:.1f}$") for ml, style in STYLES]
    left.legend(handles=[sparc, *models], loc="lower right", frameon=False,
                handlelength=1.65, labelspacing=0.18)
    right.legend(handles=[*tracers, *styles], loc="lower center", ncol=2, frameon=False,
                 columnspacing=0.7, handletextpad=0.35, handlelength=1.55, labelspacing=0.18)
    fig.savefig(output, metadata={"CreationDate": None, "Title": "Stellar mass and pilot rotation curves"})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Output figure, for example pilot_stellar_ml.pdf")
    render(parser.parse_args().output)
