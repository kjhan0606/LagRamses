"""Cross-identify imaging candidates and render optical/H I review sheets."""
import argparse
import csv
import hashlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord, search_around_sky
from astropy.io import fits
from astropy.wcs import WCS


Q0 = 0.2
MATCH_RADIUS = 120 * u.arcsec


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def coords(rows):
    return SkyCoord([float(r["ra"]) for r in rows] * u.deg,
                    [float(r["dec"]) for r in rows] * u.deg, frame="icrs")


def inclination(axis_ratio):
    if not 0 < axis_ratio <= 1:
        return np.nan
    cos2 = max(0.0, (axis_ratio**2 - Q0**2) / (1 - Q0**2))
    return float(np.rad2deg(np.arccos(np.sqrt(cos2))))


def crossmatch(candidates, catalogue, opt):
    candidate_sky = coords(candidates)
    catalogue_sky = coords(catalogue)
    index_hi, index_xsc, distances, _ = search_around_sky(candidate_sky, catalogue_sky, MATCH_RADIUS)
    matches = {i: [] for i in range(len(candidates))}
    pair_rows = []
    for hi_i, xsc_i, sep in zip(index_hi, index_xsc, distances, strict=True):
        xsc = catalogue[xsc_i]
        pair = dict(name=candidates[hi_i]["name"], separation_arcsec=sep.arcsec,
                    **xsc, inclination_j=inclination(float(xsc["j_ba"] or "nan")),
                    inclination_h=inclination(float(xsc["h_ba"] or "nan")),
                    inclination_k=inclination(float(xsc["k_ba"] or "nan")))
        matches[hi_i].append(pair)
        pair_rows.append(pair)
    output = []
    for i, source in enumerate(candidates):
        found = sorted(matches[i], key=lambda r: float(r["separation_arcsec"]))
        nearby = [row for row in found if row["separation_arcsec"] <= 45]
        nearest = found[0] if found else {}
        optical = opt.get(source["name"], {})
        result = dict(name=source["name"], team_release=source["team_release"],
                      ra=source["ra"], dec=source["dec"],
                      corrected_span_i35_beams=source["corrected_span_i35_beams"],
                      optical_preview=optical.get("status", "not_requested"),
                      xsc_matches_120=len(found), xsc_matches_45=len(nearby),
                      nearest_xsc=nearest.get("designation", ""),
                      nearest_arcsec=nearest.get("separation_arcsec", ""),
                      xsc_k_radius_arcsec=nearest.get("r_k20fe", ""),
                      xsc_i_j=nearest.get("inclination_j", ""),
                      xsc_i_h=nearest.get("inclination_h", ""),
                      xsc_i_k=nearest.get("inclination_k", ""),
                      xsc_k_pa=nearest.get("k_phi", ""),
                      xsc_vc=nearest.get("vc", ""), xsc_cc_flg=nearest.get("cc_flg", ""),
                      xsc_use_src=nearest.get("use_src", ""))
        output.append(result)
    write(Path("counterparts.csv"), output)
    if pair_rows:
        write(Path("xsc_matches.csv"), pair_rows)
    return output, matches


def verified_fits(path, manifest):
    if path.stat().st_size != int(manifest["bytes"]):
        raise ValueError(f"Byte count mismatch {path}")
    if hashlib.sha256(path.read_bytes()).hexdigest() != manifest["sha256"]:
        raise ValueError(f"Checksum mismatch {path}")
    data, header = fits.getdata(path, header=True)
    return np.asarray(data, dtype=float), WCS(header).celestial


def rgb_display(cube):
    # Common display stretch preserves approximate colours and exposes diffuse light.
    background = np.nanmedian(cube, axis=(1, 2), keepdims=True)
    signal = np.nan_to_num(cube - background, nan=0.0)
    signal = np.maximum(signal, 0.0)
    scale = np.percentile(signal.mean(axis=0), 99.5)
    if scale <= 0:
        scale = max(float(signal.max()), 1e-12)
    scaled = np.arcsinh(10 * signal / scale) / np.arcsinh(10)
    return np.clip(scaled[::-1].transpose(1, 2, 0), 0, 1)


def sheet_panel(fig, position, candidate, matches, opt, hi, optical_dir, hi_dir):
    optical_data, optical_wcs = verified_fits(optical_dir / opt["file"], opt)
    hi_data, hi_wcs = verified_fits(hi_dir / hi["file"], hi)
    ax = fig.add_subplot(3, 3, position, projection=optical_wcs)
    ax.imshow(rgb_display(optical_data), origin="lower", interpolation="nearest")
    beam = (np.pi / (4 * np.log(2)) * float(candidate["beam_major_arcsec"])
            * float(candidate["beam_minor_arcsec"]))
    density = (2.12 * (1 + float(candidate["redshift"]))**4 * hi_data.squeeze()
               * float(candidate["calibration_scale"]) / beam)
    ax.contour(density, levels=[0.5, 1, 2], colors=["#71d9ff", "#3de3c0", "#ffff9d"],
               linewidths=[0.8, 1.0, 1.0], transform=ax.get_transform(hi_wcs))
    ax.scatter(float(candidate["ra"]), float(candidate["dec"]), transform=ax.get_transform("icrs"),
               marker="+", color="#ff55ff", s=75, linewidths=1.2)
    for match in matches:
        ax.scatter(float(match["ra"]), float(match["dec"]), transform=ax.get_transform("icrs"),
                   marker="o", edgecolor="white", facecolor="none", s=36, linewidth=0.8)
    ax.set_xlim(-0.5, optical_data.shape[2] - 0.5)
    ax.set_ylim(-0.5, optical_data.shape[1] - 0.5)
    for coordinate in ax.coords:
        coordinate.set_ticks_visible(False)
        coordinate.set_ticklabel_visible(False)
        coordinate.set_axislabel("")
    ax.text(0.025, 0.98, candidate["name"], color="white", va="top", fontsize=9,
            transform=ax.transAxes, bbox=dict(facecolor="black", alpha=.65, pad=2, edgecolor="none"))
    note = f"{float(candidate['corrected_span_i35_beams']):.1f} beams at trial i=35°"
    if matches:
        near = min(matches, key=lambda r: r["separation_arcsec"])
        note += f"\nXSC {float(near['separation_arcsec']):.1f}″"
    ax.text(0.025, 0.025, note, color="white", va="bottom", fontsize=8,
            transform=ax.transAxes, bbox=dict(facecolor="black", alpha=.65, pad=2, edgecolor="none"))


def main(audit, xsc, optical_manifest, hi_manifest, optical_dir, hi_dir):
    candidates = read(audit)
    catalogue = read(xsc)
    opt = {row["name"]: row for row in read(optical_manifest)}
    hi = {row["name"]: row for row in read(hi_manifest)}
    if len(candidates) != 350 or len(opt) != 100 or len(hi) != 350:
        raise ValueError("Registered candidate manifest changed")
    results, matches = crossmatch(candidates, catalogue, opt)
    counts = [r for r in results if r["xsc_matches_45"] == 1 and r["xsc_matches_120"] == 1]
    print(f"{len(counts)} / 350 unique XSC counterparts within 45 arcsec, with no second XSC source within 120 arcsec")
    priority = [i for i, source in enumerate(candidates) if float(source["corrected_span_i0_beams"]) >= 6]
    close_priority = [results[i] for i in priority if results[i]["xsc_matches_45"] == 1 and results[i]["xsc_matches_120"] == 1]
    print(f"{len(close_priority)} / 100 priority sources with uniquely close XSC match")
    plausible_incl = [r for r in close_priority if 35 <= float(r["xsc_i_k"]) <= 75]
    print(f"{len(plausible_incl)} of those 100 have uniquely close XSC match and provisional K inclination in 35–75 degrees")
    rendered = [i for i, source in enumerate(candidates) if opt.get(source["name"], {}).get("status") == "downloaded"]
    with PdfPages("optical_hi_review.pdf") as pdf:
        for start in range(0, len(rendered), 9):
            fig = plt.figure(figsize=(11.1, 11.3))
            fig.subplots_adjust(left=.01, right=.99, bottom=.01, top=.955, wspace=.015, hspace=.015)
            fig.suptitle("Optical counterpart review | H I contours 0.5, 1, 2 M☉ pc⁻² (projected) | + H I centre | ○ XSC", fontsize=11)
            for position, i in enumerate(rendered[start:start + 9], 1):
                source = candidates[i]
                name = source["name"]
                sheet_panel(fig, position, source, matches[i], opt[name], hi[name], optical_dir, hi_dir)
            page = start // 9 + 1
            pdf.savefig(fig, dpi=125)
            fig.savefig(f"sheet_{page:02d}.png", dpi=110)
            plt.close(fig)
    print(f"{len(rendered)} optical/H I panels rendered; no final association or inclination is assigned")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("audit", "xsc", "optical_manifest", "hi_manifest", "optical_dir", "hi_dir"):
        parser.add_argument(arg, type=Path)
    main(**vars(parser.parse_args()))
