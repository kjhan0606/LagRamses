"""Measure independent PHANGS CO coverage at the fixed NGC 4826 apertures."""
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from things_co4826 import FRAMES, PA, RADII, SCALES, TARGET
from things_grav import ROOT, feasible, forces, project, read_csv, run, selftest, write_csv

ARCHIVE = ("https://www.canfar.net/storage/vault/file/phangs/RELEASES/"
           "PHANGS-ALMA/by_galaxy/ngc4826/")
DIGESTS = {
    "broad_mom0": "a69a80f502e6fc8491a51244b519358ccdb58579532cbef9686ba7c391771ae9",
    "strict_mom0": "8e407c177e9c4aad8066836d1c1c9a9e346864d71748367240abb27c07224a13",
    "broad_emom0": "1477d238ec1abb8353456ca9174324ca16b18cbf0cc1889410a69934de45e196",
}


def compare(images, gas, maps):
    planes, manifest = {}, []
    first_wcs = None
    for label, digest in DIGESTS.items():
        name = f"ngc4826_12m+7m+tp_co21_{label}.fits"
        path = maps / name
        assert sha256(path.read_bytes()).hexdigest() == digest
        plane, header = fits.getdata(path, header=True)
        assert header["OBJECT"] == "NGC4826" and header["BUNIT"] == "K km s-1"
        assert plane.shape == (581, 696)
        current_wcs = WCS(header).celestial
        if first_wcs is None:
            first_wcs = current_wcs
        else:
            assert current_wcs.wcs.compare(first_wcs.wcs)
        planes[label] = plane.astype(float)
        manifest.append(dict(product=label, url=ARCHIVE + name, sha256=digest,
                             beam_arcsec=header["BMAJ"] * 3600))

    control = {(dx, row["iso"], float(row["t"]), float(row["eps"])): row
               for dx, job in ((4, 1764164), (2, 1764165))
               for row in read_csv(ROOT / f"things_grav_{job}/details.csv")
               if row["name"] == TARGET and row["bins"] == "24" and float(row["pa"]) == PA}
    assert len(control) == 32
    wcs = first_wcs
    pixel_arcsec = np.linalg.svd(wcs.pixel_scale_matrix, compute_uv=False) * 3600
    area_arcsec2 = abs(np.linalg.det(wcs.pixel_scale_matrix)) * 3600**2
    coverage, details = [], []
    broad, strict, uncertainty = planes.values()

    def collect(iso, thickness, centre, kpc, rotate, sky, baryons):
        # Adopt the same constant CO(2-1) conversion as the NGC 3351 imaging test.
        pixel_mass = (4.35 / 0.65) * area_arcsec2 * (1000 * kpc)**2
        co_sources = []
        for intensity in (broad, strict):
            detected = np.isfinite(intensity) & (intensity > 0)
            x, y = rotate(*project(wcs, centre, detected))
            co_sources.append((x, y, intensity[detected] * pixel_mass))
        cx, cy = np.rint(wcs.world_to_pixel(centre)).astype(int)
        n = int(np.ceil(120 / min(pixel_arcsec)))
        iy, ix = np.mgrid[cy-n:cy+n+1, cx-n:cx+n+1]
        offset = wcs.pixel_to_world(ix, iy).transform_to(centre.skyoffset_frame())
        east, north = offset.lon.arcsec, offset.lat.arcsec
        radius = np.hypot(*rotate(east, north))
        assert min(radius[0].min(), radius[-1].min(), radius[:, 0].min(),
                   radius[:, -1].min()) > max(RADII) + 4
        angle = np.rad2deg(np.arctan2(east, north))
        inside = (ix >= 0) & (ix < broad.shape[1]) & (iy >= 0) & (iy < broad.shape[0])
        for ring, side in product(RADII, (0, 180)):
            delta = (angle - PA - side + 180) % 360 - 180
            aperture = (radius >= ring - 4) & (radius < ring + 4) & (delta >= -7.5) & (delta < 7.5)
            take = aperture & inside
            samples = [plane[iy[take], ix[take]] for plane in (broad, strict, uncertainty)]
            errors = samples[2][np.isfinite(samples[2]) & (samples[2] > 0)]
            coverage.append(dict(iso=iso, thickness=thickness, radius_arcsec=ring, side=side,
                                 footprint=take.sum() / aperture.sum(),
                                 broad_finite=np.isfinite(samples[0]).sum() / aperture.sum(),
                                 strict_finite=np.isfinite(samples[1]).sum() / aperture.sum(),
                                 error_finite=len(errors) / aperture.sum(),
                                 median_integrated_error=float(np.median(errors)) if len(errors) else ""))
        delta = (sky - PA + 180) % 360 - 180
        wedge = np.floor(np.round(delta / 15 + 0.5, 10)) == 0
        for dx, softening in product((4, 2), (8., 16.)):
            reference = control[dx, iso, thickness, softening]
            fields = forces([(x, y, m / kpc**2) for x, y, m in baryons + co_sources], dx, softening)
            for mask, scale in [("none", 0.)] + list(product(("broad", "strict"), SCALES)):
                row = dict(dx=dx, softening=softening, iso=iso, thickness=thickness, mask=mask, scale=scale)
                for frame, (atomic, stars, co_broad, co_strict) in zip(FRAMES, fields):
                    co = co_strict if mask == "strict" else co_broad
                    acceleration = (atomic + scale * co)[..., None] + stars[..., None] * [0.5, 0.7]
                    left, right = acceleration[:, wedge], np.roll(acceleration, 180, axis=1)[:, wedge]
                    interval = feasible(left, right)
                    row[frame + "_lo"], row[frame + "_hi"] = interval or ("", "")
                    if mask == "none":
                        assert interval is not None
                        np.testing.assert_allclose(interval, [float(reference[frame + suffix])
                                                              for suffix in ("_lo", "_hi")], atol=1e-10)
                    assert min(left.min(), right.min()) > 0
                    row[frame + "_worst_dex"] = abs(np.log10(left / right)).max()
                details.append(row)

    run(images, gas, ROOT / "things_light_1764163", 2, target=TARGET, collect=collect)
    assert len(coverage) == 48 and len(details) == 224
    summary = []
    for mask, scale in sorted({(row["mask"], row["scale"]) for row in details}):
        subset = [row for row in details if (row["mask"], row["scale"]) == (mask, scale)]
        lo = max(row[frame + "_lo"] or 1. for row in subset for frame in FRAMES)
        hi = min(row[frame + "_hi"] or 0. for row in subset for frame in FRAMES)
        summary.append(dict(mask=mask, scale=scale, lo=lo if lo <= hi else "", hi=hi if lo <= hi else "",
                            raw_max_dex=max(row["raw_worst_dex"] for row in subset),
                            central_max_dex=max(row["central_worst_dex"] for row in subset)))
    for name, table in (("summary", summary), ("details", details), ("coverage", coverage),
                        ("map_manifest", manifest)):
        write_csv(Path(name + ".csv"), table)


if __name__ == "__main__":
    assert __debug__
    selftest()
    compare(*map(Path, sys.argv[1:]))
