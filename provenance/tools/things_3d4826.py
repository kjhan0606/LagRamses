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


def compare(images, gas, maps, *, refine=False):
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
    grids = ("fine", "finer") if refine else ("base", "wide", "fine")
    widths = (4, 8, 16) if refine else ()
    frames = (*FRAMES, *(f"gaussian_{width}" for width in widths))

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
        layouts = {"base": (n, 4), "wide": (3 * n // 2, 4),
                   "fine": (2 * n, 2), "finer": (4 * n, 1)}
        for grid in grids:
            size, dx = layouts[grid]
            sampled = {}
            # Truncate the separable Gaussian at six standard deviations in each direction.
            xy = (np.arange(size) + .5 - size / 2) * dx
            gaussian_windows = []
            for width in widths:
                window = abs(xy) <= 6 * width
                weight = np.exp(-.5 * (xy[window] / width)**2)
                gaussian_windows.append((window, weight / weight.sum()))
            for name, source, height in components:
                field = component(source, height, size, dx, kpc)
                center_slice = slice(size//2-1, size//2+1)
                centre_force = field[:, center_slice, center_slice].mean(axis=(1, 2))
                vector = np.stack([map_coordinates(a, points / dx + size/2 - .5, order=1)
                                   for a in field])
                inward = -(vector * unit[:, None, :]).sum(axis=0)
                smoothed = [inward + (field[:, window][:, :, window] @ weight @ weight) @ unit
                            for window, weight in gaussian_windows]
                sampled[name] = inward, inward + centre_force @ unit, *smoothed

            for mask, scale in CASES:
                row = dict(grid=grid, n=size, dx=dx, iso=iso, thickness=thickness,
                           mask=mask, scale=scale)
                for index, frame in enumerate(frames):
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
    assert len(details) == 8 * len(grids) * len(CASES)
    for grid, (mask, scale) in product((*grids, "all"), CASES):
        subset = [row for row in details if (row["mask"], row["scale"]) == (mask, scale)
                  and (grid == "all" or row["grid"] == grid)]
        assert len(subset) == (8 * len(grids) if grid == "all" else 8)
        for frame in frames:
            matching = ("raw", frame) if frame != "raw" else ("raw",)
            lo = max(row[name + "_lo"] or 1. for row in subset for name in matching)
            hi = min(row[name + "_hi"] or 0. for row in subset for name in matching)
            summary.append(dict(grid=grid, frame=frame, mask=mask, scale=scale,
                                lo=lo if lo <= hi else "", hi=hi if lo <= hi else "",
                                passed=lo <= hi, max_dex=max(row[frame + "_worst_dex"] for row in subset)))
    write_csv(Path("details.csv"), details)
    write_csv(Path("summary.csv"), summary)


if __name__ == "__main__":
    assert __debug__
    selftest()
    args = sys.argv[1:]
    assert len(args) == 3 or (len(args) == 4 and args[3] == "--refine")
    compare(*map(Path, args[:3]), refine=len(args) == 4)
