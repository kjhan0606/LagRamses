"""Aperture photometry of masked integrated H I emission at alternative centres."""
from pathlib import Path
import numpy as np

from rar_paper2_wallaby_hi_radial import read, read_maps
from rar_paper2_wallaby_optical_geometry import offsets, ellipse_radius, write

ROOT = Path("provenance/results")


def index(path):
    return {r["name"]:r for r in read(ROOT / path)}


def apertures(data, centre, incl, pa, oversample):
    # Fractional pixel areas in three projected annuli on the original image.
    yy, xx = np.indices(data["image"].shape)
    weights = np.zeros((3, *xx.shape))
    grid = (np.arange(oversample) + .5)/oversample - .5
    for dy in grid:
        for dx in grid:
            east, north = offsets(data["wcs"], xx + dx, yy + dy, *centre)
            radii = ellipse_radius(east, north, 0., 0., np.cos(np.deg2rad(incl)), pa)/data["beam_major"]
            for i in range(3):
                weights[i] += (radii >= i) & (radii < i+1)
    weights /= oversample**2
    rows = []
    for i, w in enumerate(weights):
        ideal = np.pi * (2*i+1) * data["beam_major"]**2 * np.cos(np.deg2rad(incl))
        coverage = w.sum()*data["pixel_area"]/ideal
        if abs(coverage-1.) > .025:
            raise ValueError("Clipped annulus or inconsistent projected pixel area")
        used = w * data["valid"]
        signal = np.sum(used[data["valid"]] * data["image"][data["valid"]])
        rows.append(dict(inner_beams=i, outer_beams=i+1, area_over_geometric=coverage,
                         aperture_beam_areas=w.sum()*data["pixel_area"]/data["beam_area"],
                         selected_fraction=used.sum()/w.sum(), detected_sum_over_aperture=signal/w.sum(),
                         selected_mean=(signal/used.sum() if used.sum() else None)))
    return rows


def main():
    targets = index("rar_p2_dr2h_select_1773332/candidates.csv")
    assoc = index("rar_p2_dr2h_groups_1773311/associations.csv")
    geom = index("rar_p2_dr2h_groups_1773311/geometry_summary.csv")
    maps = index("rar_p2_dr2h_optical_1769304/merged_manifest.csv")
    counts = index("rar_p2_dr2h_chancount_1773200/manifest.csv")
    sim = {r["pgc"]:r for r in read(ROOT/"wallaby_dr2h_aliases/aliases.csv")}
    out = []
    for name, src in targets.items():
        kt = assoc[name]
        obj = sim[kt["pgc"]]
        if not (maps[name]["file"].endswith("_mom0.fits") and counts[name]["file"].endswith("_chan.fits")
                and maps[name]["id"] == counts[name]["id"] and maps[name]["plane"] == counts[name]["plane"]):
            raise ValueError("Unexpected image identity")
        data = read_maps(src, maps, counts, Path(maps[name]["map_dir"]),
                         Path("/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_chancount_1773200/channel_count"))
        np.testing.assert_allclose(float(src["beam_major_arcsec"]), data["beam_major"])
        for method, pos in (("optical", (kt["centre_ra"], kt["centre_dec"])),
                            ("HI_catalogue", (src["ra"], src["dec"])),
                            ("group_catalogue", (kt["ra"], kt["dec"])),
                            ("SIMBAD", (obj["ra_deg"], obj["dec_deg"]))):
            centre = tuple(map(float, pos))
            for sub in (4, 8):
                rows = apertures(data, centre, float(geom[name]["inclination_r_deg"]),
                                 float(geom[name]["pa_r_deg"]), sub)
                for r in rows:
                    out.append(dict(target=name, centre=method, ra_deg=centre[0], dec_deg=centre[1],
                                    subpixels_per_axis=sub, **r))
    write(Path("annuli.csv"), out)
    summary = []
    for name in targets:
        for method in ("optical", "HI_catalogue", "group_catalogue", "SIMBAD"):
            group = [r for r in out if r["target"] == name and r["centre"] == method]
            series = {}
            for sub in (4, 8):
                a, b, c = [r for r in group if r["subpixels_per_axis"] == sub]
                assert b["detected_sum_over_aperture"] > 0 and c["detected_sum_over_aperture"] > 0
                series[sub] = (a["detected_sum_over_aperture"]/b["detected_sum_over_aperture"],
                               a["detected_sum_over_aperture"]/c["detected_sum_over_aperture"])
            summary.append(dict(target=name, centre=method, inner_to_second=series[8][0],
                                inner_to_third=series[8][1], central_selected_fraction=a["selected_fraction"],
                                max_ratio_change=max(abs(v-w) for v,w in zip(series[4], series[8]))))
    write(Path("contrasts.csv"), summary)


if __name__ == "__main__":
    main()
