"""Local rotation-curve contrasts on three development galaxies."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import tarfile

import numpy as np

from ddo154_feature_uncertainty import interpolation_weights, sensitivity
from ngc2403_cpu512_radial_holdout import sha256
from ngc2403_external_halo import dm_v2
from ngc2403_radial_contrast import HALO_CURVES, RESULTS, contrast_weights, read_rings

FIG7 = "1d15fc64c1676126d6761b8cd2881258fa5d959a7a3df97810db8f376b872c81"
FIG25 = "22c0b5f5fdd5f572e75947fdd58c0f2cdf7cb6f1cab225c2120d867fc0f37fd8"


def bar_half(lines, x, y, height):
    """Follow one series of relative moves in the original SM vector data."""
    start = lines.index(f"{x} {y} M 0 {height} l")
    bars = [(x, y, height)]
    for line in lines[start+1:]:
        if line in ("0 0 l", "CS M"):
            continue
        match = re.fullmatch(r"(-?\d+) (-?\d+) m 0 (-?\d+) l", line)
        if not match:
            break
        dx, dy, next_height = map(int, match.groups())
        x += dx
        y += height + dy
        bars.append((x, y, next_height))
        height = next_height
    return np.asarray(bars)


def figure_curves(path):
    with tarfile.open(path, "r:*") as archive:
        raw = archive.extractfile("fig7.ps").read()
        mass_panel = archive.extractfile("fig25.ps").read()
    if hashlib.sha256(raw).hexdigest() != FIG7 or hashlib.sha256(mass_panel).hexdigest() != FIG25:
        raise ValueError("Unrecognized de Blok et al. figure")
    lines = raw.decode("ascii").splitlines()
    starts = {"THINGS": (451, 316, 85, -24), "Begeman": (479, 870, 123, -123),
              "Sicking": (474, 823, 93, -92), "Fraternali": (496, 1009, 101, -102)}
    curves = {}
    # The 288 THINGS rings have a published spacing of 4 arcsec.
    angles = np.arange(1, 289)*4
    offsets = bar_half(lines, *starts["THINGS"][:3])[:, 0]-445
    pixels_per_arcsec = float(angles @ offsets / (angles @ angles))
    np.testing.assert_allclose(angles*pixels_per_arcsec, offsets, rtol=0, atol=1.1)
    for name, (x, y, up, down) in starts.items():
        hi = bar_half(lines, x, y, up)
        lo = bar_half(lines, x, y, down)
        np.testing.assert_array_equal(hi[:, :2], lo[:, :2])
        order = np.argsort(hi[:, 0])
        hi, lo = hi[order], lo[order]
        if not (np.all(hi[:, 2] > 0) and np.all(lo[:, 2] < 0) and np.all(np.diff(hi[:, 0]) > 0)):
            raise ValueError(f"Incorrect Figure 7 error bars for {name}")
        # Calibrate the common horizontal axis from the published 4-arcsec rings.
        # Table 2 rounds the distance to one decimal place.
        offsets = hi[:, 0]-445
        radius = np.deg2rad(offsets / pixels_per_arcsec / 3600)*3200
        speed = (hi[:, 1]-292) * 160/1969
        err = (hi[:, 2]-lo[:, 2]) * 80/1969
        if name == "THINGS":
            radius = np.deg2rad(angles/3600)*3200
        curves[name] = radius, speed, err
    # Figure 25 independently plots the two envelopes in the mass-model panel.
    envelope = []
    panel = mass_panel.decode("ascii").replace("\nCS M\n", "\n")
    for y in (1337, 1259):
        path = panel.split(f"301 {y} M ", 1)[1]
        block = re.match(r"(?:\d+ -?\d+ l\n)+", path)
        dy = [int(s.split()[1]) for s in block[0].splitlines()]
        envelope.append((y+np.r_[0, np.cumsum(dy)]-1287) * 150/847)
    hi, lo = envelope
    _, v, e = curves["THINGS"]
    # Figure 7 clips the first lower error bar at V=0.
    speed_diff = float(np.max(np.abs(((hi+lo)/2-v)[1:])))
    error_diff = float(np.max(np.abs(((hi-lo)/2-e)[1:])))
    if speed_diff > .30 or error_diff > .12:
        raise ValueError("Figure 25 disagrees with the Figure 7 velocity or error scale")
    implied_distance = (pixels_per_arcsec * 15/1441) / np.deg2rad(1/3600) / 1000
    return curves, dict(pixels_per_arcsec=pixels_per_arcsec, figure_implied_distance_mpc=implied_distance,
                        figure25_speed_max_difference_km_s=speed_diff, figure25_error_max_difference_km_s=error_diff)


def radial_projection(r, sample, aperture=0.):
    if aperture == 0:
        return interpolation_weights(r, sample)
    rows = []
    for center in sample:
        lo, hi = center-aperture/2, center+aperture/2
        knots = np.r_[lo, r[(r > lo) & (r < hi)], hi]
        weights = interpolation_weights(r, knots)
        rows.append(np.diff(knots) @ ((weights[:-1]+weights[1:])/2) / aperture)
    return np.array(rows)


def model_contrast(r, v, sample, aperture=0.):
    _, (w,) = contrast_weights(np.log10(sample), 1)
    sampled = radial_projection(r, sample, aperture) @ v
    if np.any(sampled <= 0):
        raise ValueError("Nonpositive circular speed")
    return float(w @ (2*np.log10(sampled)-np.log10(sample)))


def observed(native, sample, aperture=0.):
    radius, speeds, errors = native
    projection = radial_projection(radius, sample, aperture)
    if np.all(np.count_nonzero(projection, axis=0) <= 1):
        return sensitivity(sample, projection, speeds, errors)[0] | {"native_support_overlap": False}
    # A coarse literature curve can reuse an endpoint when interpolating a
    # nearby centre. Count the native error once, retaining its signed weight.
    _, (w,) = contrast_weights(np.log10(sample), 1)
    v = projection @ speeds
    dv = projection @ errors
    if np.any(dv >= v):
        raise ValueError("Nonpositive observed speed in the uncertainty interval")
    coeff = w[:, None] * projection
    weights = ((2/np.log(10)) * np.sum(coeff/v[:, None], axis=0)) * errors
    upper = float(np.abs(weights).sum())
    # Bound each partial derivative over the full error box before using
    # corner extrema. If a sign can change, use a conservative enclosure.
    a, b = coeff/(v-dv)[:, None], coeff/(v+dv)[:, None]
    ambiguous = (np.minimum(a,b).sum(axis=0) < 0) & (np.maximum(a,b).sum(axis=0) > 0)
    def contrast(vsample):
        return float(w @ (2*np.log10(vsample)-np.log10(sample)))
    if np.any(ambiguous):
        box = [contrast(v + sign*np.sign(w)*dv) for sign in (-1,1)]
    else:
        box = [contrast(projection @ (speeds + sign*np.sign(weights)*errors)) for sign in (-1,1)]
    return dict(radius_kpc=sample.tolist(), sampled_speed_km_s=v.tolist(), contrast_dex=contrast(v),
                diagonal_sigma_dex=float(np.linalg.norm(weights)), native_support_overlap=True,
                all_correlations_sigma_bounds_dex=[max(0., 2*float(np.abs(weights).max())-upper), upper],
                ringwise_error_box_dex=box, conservative_box_enclosure=bool(np.any(ambiguous)))


def ngc2403(figure, hashes):
    curves, calibration = figure_curves(figure)
    fields, hashes["NGC2403 fixed fields"] = read_rings(HALO_CURVES)
    anchor = RESULTS/HALO_CURVES/"halo.csv"
    hashes["NGC2403 halo"] = sha256(anchor)
    halo = np.genfromtxt(anchor, names=True, delimiter=",")
    halo = halo[halo["distance_mpc"] == 3.16]
    if len(halo) != 9:
        raise ValueError("Expected nine halo profiles at fixed distance")
    rings = fields[fields["stellar_ml"] == .5]
    curves["SPARC"] = rings["radius_kpc"] * 3.2/3.16, rings["vobs"], rings["sigma_vobs"]
    cases = {}
    for width, aperture in ((1., 0.), (1.5, 0.), (2., 0.), (2.5, 0.), (2., .5)):
        triplet = np.array([15-width, 15., 15+width])
        sample = triplet * 3.16/3.2
        # Older reductions have differing angular extents. Never extrapolate.
        obs = {label: observed(curve, triplet, aperture) for label, curve in curves.items()
               if curve[0][0] <= triplet[0]-aperture/2 and curve[0][-1] >= triplet[-1]+aperture/2}
        force_aperture = aperture * 3.16/3.2
        models = {}
        for ml in (.29, .41, .5, .7):
            f = fields[fields["stellar_ml"] == ml]
            r = f["radius_kpc"]
            nfw = []
            for h in halo:
                dark = dm_v2(r, h["dmo_m200c_msun"], h["r200c_kpc"], h["concentration"])
                v = np.sqrt(f["vbar"]**2+dark)
                value = model_contrast(r, v, sample, force_aperture)
                if h["stellar_offset_dex"] == h["c_offset_dex"] == 0:
                    np.testing.assert_allclose(v, f["vnfw"], rtol=1e-12)
                nfw.append(value)
            models[str(ml)] = {"QUMOND": model_contrast(r, f["vqumond"], sample, force_aperture),
                               "NFW_nominal": model_contrast(r, f["vnfw"], sample, force_aperture),
                               "NFW_grid_range": [min(nfw), max(nfw)],
                               "baryons": model_contrast(r, f["vbar"], sample, force_aperture)}
        key = str(width) if not aperture else f"{width}_aperture_{aperture}"
        cases[key] = {"things_radius_kpc": triplet.tolist(), "force_radius_kpc": sample.tolist(),
                             "full_aperture_kpc_at_things_distance": aperture,
                             "observed": obs, "fixed_models": models}
    coverage = {k: dict(count=len(v[0]), first_kpc=float(v[0][0]), last_kpc=float(v[0][-1]))
                for k, v in curves.items()}
    return {"radius_convention": "At THINGS distance 3.2 Mpc in all observed rows",
            "figure_7_calibration": calibration, "native_coverage": coverage, "windows_by_halfwidth_kpc": cases}


def saved(directory, hashes):
    path = RESULTS/directory/"summary.json"
    hashes[directory] = sha256(path)
    return json.loads(path.read_text())


def ngc7793(hashes):
    halo = saved("ngc7793_photometric_halo_20261203", hashes)
    kinematics = saved("ngc7793_outer_holdout_20261203", hashes)["holdout"]
    things = saved("ngc7793_things_outer_20261203", hashes)["digitized_things_curve"]
    angles = np.asarray(halo["outer_angles_arcsec"])
    np.testing.assert_array_equal(angles, kinematics["angles_arcsec"])
    # First, middle and last of the 240–390 arcsec comparison, available in all three tracers.
    selected = np.array([240., 300., 390.])
    kpc = np.deg2rad(1/3600) * halo["distance_mpc"] * 1000
    sample = selected*kpc
    obs = {tracer: observed((angles*kpc, np.asarray(v["speed_km_s"]), np.asarray(v["error_km_s"])), sample)
           for tracer, v in kinematics["observations"].items()}
    obs["THINGS"] = observed((np.array(things["radius_arcsec"])*kpc, np.array(things["speed_km_s"]),
                              np.array(things["plotted_error_km_s"])), sample)
    nfw = [model_contrast(angles*kpc, np.asarray(case["speed_km_s"]), sample)
           for grid in halo["nfw_plus_baryons"].values() for case in grid]
    return dict(angles_arcsec=selected.tolist(), observed=obs,
                QUMOND=model_contrast(angles*kpc, np.asarray(halo["qumond"]["speed_km_s"]), sample),
                NFW_grid_range=[min(nfw), max(nfw)])


def ddo154(hashes):
    source = saved("ddo154_feature_uncertainty_20261203", hashes)
    things = saved("ddo154_things_feature_20261203", hashes)
    return dict(observed={**source["observational_contrasts"]["catalogue"],
                          "THINGS": things["feature_contrasts"]["catalogue"]["THINGS"]},
                NFW_grid_range=source["catalogue_photometric_nfw_contrast_range_dex"])


def plot(result, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    n2403 = result["NGC2403"]["windows_by_halfwidth_kpc"]["2.0"]
    model = n2403["fixed_models"]["0.5"]
    panels = [("NGC 2403", "13, 15, 17 kpc", n2403["observed"], model["QUMOND"], model["NFW_grid_range"]),
              ("NGC 7793", "240″, 300″, 390″", result["NGC7793"]["observed"],
               result["NGC7793"]["QUMOND"], result["NGC7793"]["NFW_grid_range"]),
              ("DDO 154", "1.97, 3.95, 5.92 kpc", result["DDO154"]["observed"],
               None, result["DDO154"]["NFW_grid_range"])]
    fig, axes = plt.subplots(3, sharex=True, figsize=(6.3, 7.4),
                             gridspec_kw={"height_ratios": [8.3, 6.3, 5.3], "hspace": 0})
    for ax, (galaxy, radii, obs, qumond, nfw) in zip(axes, panels):
        ax.axvline(0, color="0.7", lw=.8)
        names = []
        for label, row in obs.items():
            y = len(names)
            names.append({"hi": "H I (Carignan–Puche)", "halpha": "Hα (Dicaire)"}.get(label, label))
            lo, hi = row["ringwise_error_box_dex"]
            ax.plot([lo, hi], [y, y], "|-", color="0.48", lw=1, ms=5)
            ax.plot(row["contrast_dex"], y, "o", color="0.22", ms=4)
        if qumond is not None:
            ax.plot(qumond, len(names), "D", color="#a84527", ms=5)
            names.append("QUMOND")
        ax.plot(nfw, [len(names)]*2, "|-", color="#176599", lw=2, ms=6)
        names.append("Baryons + NFW")
        ax.set_yticks(range(len(names)), names)
        ax.set_ylim(len(names)-.45, -1.35)
        ax.text(.025, .96, f"{galaxy}    {radii}", transform=ax.transAxes, va="top", fontsize=10)
        ax.xaxis.set_major_locator(MultipleLocator(.05))
        ax.tick_params(axis="y", length=0, labelsize=9)
        ax.tick_params(axis="x", direction="in", top=True)
    axes[-1].set_xlabel("Local acceleration contrast [dex]")
    fig.subplots_adjust(left=.26, right=.98, bottom=.12, top=.985)
    fig.text(.045, .02, "Grey bars span the quoted ring-error ranges propagated into contrast.\n"
             "Blue intervals span photometric halo models.", fontsize=8, color="0.25")
    with path.open("xb") as stream:
        fig.savefig(stream, format="pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("deblok_arxiv_source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--figure", type=Path, help="Write a PDF of the main comparisons")
    args = parser.parse_args()
    hashes = {"de Blok et al. Figure 7": FIG7, "de Blok et al. Figure 25": FIG25}
    result = dict(NGC2403=ngc2403(args.deblok_arxiv_source, hashes),
                  NGC7793=ngc7793(hashes), DDO154=ddo154(hashes), input_sha256=hashes)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
    if args.figure:
        plot(result, args.figure)
