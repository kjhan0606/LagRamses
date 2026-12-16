"""Test the fixed NGC 4826 match with finite-thickness 3D baryonic fields."""
from itertools import product
from pathlib import Path
import sys

from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import map_coordinates

from things_co4826 import PA, SCALES, TARGET
from things_grav import ROOT, feasible, points, project, read_csv, read_image, run, selftest, unit, write_csv
from things_phangs4826 import DIGESTS
from tctr3351 import component

FRAMES = ("raw", "point")
MASKS = ("broad", "strict")
CASES = (("none", 0.), *product(MASKS, SCALES))


def compare(images, gas, maps):
    co_maps = {}
    for mask in MASKS:
        label = f"{mask}_mom0"
        filename = f"ngc4826_12m+7m+tp_co21_{label}.fits"
        image, header = read_image(maps, dict(file=filename, sha256=DIGESTS[label]))
        assert header["OBJECT"] == "NGC4826" and header["BUNIT"] == "K km s-1"
        co_maps[mask] = image, WCS(header).celestial
    ledger = read_csv(ROOT / "things_phangs4826_1764394/sources.csv")
    source_rows = {(row["iso"], float(row["t"])): row for row in ledger}
    details, summary = [], []

    def collect(iso, thickness, centre, kpc, rotate, sky, sources):
        atomic, stars = sources
        previous = source_rows[iso, thickness]
        np.testing.assert_allclose([atomic[2].sum(), stars[2].sum()],
                                   [float(previous["gas"]), float(previous["unit_stars"])], rtol=1e-12)
        components = [("stars", stars, .30), ("atomic", atomic, .15)]
        for name, (image, wcs) in co_maps.items():
            detected = np.isfinite(image) & (image > 0)
            x, y = rotate(*project(wcs, centre, detected))
            pixel_area = abs(np.linalg.det(wcs.pixel_scale_matrix)) * (3600 * kpc * 1000)**2
            components.append((name, (x, y, image[detected] * pixel_area * (4.35 / 0.65)), .10))

        extent = max(np.max(np.abs(axis)) for _, source, _ in components for axis in source[:2])
        n = max(320, 64 * int(np.ceil((extent + 192) / 128)))
        if n > 640:
            raise ValueError(f"Unexpected source extent {extent:.1f} arcsec")
        delta = (sky - PA + 180) % 360 - 180
        wedge = np.floor(np.round(delta / 15 + 0.5, 10)) == 0
        assert wedge.any()
        for grid, size, dx in (("base", n, 4), ("wide", 3 * n // 2, 4), ("fine", 2 * n, 2)):
            sampled = {}
            for name, source, height in components:
                field = component(source, height, size, dx, kpc)
                center_slice = slice(size//2-1, size//2+1)
                centre_force = field[:, center_slice, center_slice].mean(axis=(1, 2))
                vector = np.stack([map_coordinates(a, points / dx + size/2 - .5, order=1)
                                   for a in field])
                inward = -(vector * unit[:, None, :]).sum(axis=0)
                sampled[name] = inward, inward + centre_force @ unit

            for mask, scale in CASES:
                row = dict(grid=grid, n=size, dx=dx, iso=iso, thickness=thickness,
                           mask=mask, scale=scale)
                for index, frame in enumerate(FRAMES):
                    baryons = sampled["atomic"][index]
                    if mask != "none":
                        baryons = baryons + scale * sampled[mask][index]
                    acceleration = baryons[..., None] + sampled["stars"][index][..., None] * [.5, .7]
                    left, right = acceleration[:, wedge], np.roll(acceleration, 180, axis=1)[:, wedge]
                    assert min(left.min(), right.min()) > 0
                    interval = feasible(left, right)
                    row[frame + "_lo"], row[frame + "_hi"] = interval or ("", "")
                    row[frame + "_worst_dex"] = abs(np.log10(left / right)).max()
                details.append(row)

    run(images, gas, ROOT / "things_light_1764163", 2, target=TARGET, collect=collect)
    assert len(details) == 8 * 3 * len(CASES)
    for grid, (mask, scale) in product(("base", "wide", "fine", "all"), CASES):
        subset = [row for row in details if (row["mask"], row["scale"]) == (mask, scale)
                  and (grid == "all" or row["grid"] == grid)]
        assert len(subset) == (24 if grid == "all" else 8)
        lo = max(row[frame + "_lo"] or 1. for row in subset for frame in FRAMES)
        hi = min(row[frame + "_hi"] or 0. for row in subset for frame in FRAMES)
        summary.append(dict(grid=grid, mask=mask, scale=scale, lo=lo if lo <= hi else "",
                            hi=hi if lo <= hi else "", passed=lo <= hi,
                            raw_max_dex=max(row["raw_worst_dex"] for row in subset),
                            point_max_dex=max(row["point_worst_dex"] for row in subset)))
    write_csv(Path("details.csv"), details)
    write_csv(Path("summary.csv"), summary)


if __name__ == "__main__":
    assert __debug__
    selftest()
    compare(*map(Path, sys.argv[1:]))
