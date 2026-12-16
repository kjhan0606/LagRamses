"""Check the fixed NGC 4826 baryonic match with the mapped BIMA SONG CO."""
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from things_grav import ROOT, feasible, forces, project, read_csv, run, selftest, write_csv

TARGET = "NGC 4826"
PA = 142.5
RADII = (40, 72, 104)
GAINS = (0.25, 0.5)
SCALES = (0.5, 1., 2.)
FRAMES = ("raw", "central")
FILES = {
    "NGC4826.bima12m.mmom0.fits.gz": "2db2f116ab6963780d21afc684e4cc9e9882f95564931fb7719682cb6ca6a8bb",
    "NGC4826.primary_gain.fits.gz": "cfbaea1c80591db565b26c88c678e47ccf7c4977a717b8b6c9e158c97c8a4ca1",
}
ARCHIVE = "https://ned.ipac.caltech.edu/level5/March02/SONG/"


def read_map(directory, filename, unit):
    path = directory / filename
    assert sha256(path.read_bytes()).hexdigest() == FILES[filename]
    image, header = fits.getdata(path, header=True)
    assert header["OBJECT"] == "NGC4826" and header["BUNIT"] == unit
    plane = image.squeeze().astype(float)
    assert plane.shape == (333, 343)
    return plane, header, WCS(header).celestial


def compare(images, gas, maps):
    intensity_name, gain_name = FILES
    intensity, header, wcs = read_map(maps, intensity_name, "JY/BEAM.KM/S")
    gain, _, gain_wcs = read_map(maps, gain_name, "GAIN")
    selected, = [row for row in read_csv(ROOT / "things_joint_1764168/ranges.csv")
                 if row["name"] == TARGET and row["both_lo"]]
    assert float(selected["pa"]) == PA and selected["bins"] == "24"

    controls = {}
    for dx, job in ((4, 1764164), (2, 1764165)):
        for row in read_csv(ROOT / f"things_grav_{job}/details.csv"):
            if row["name"] == TARGET and row["bins"] == "24" and float(row["pa"]) == PA:
                controls[dx, row["iso"], float(row["t"]), float(row["eps"])] = row
    assert len(controls) == 32

    def sample_gain(x, y):
        gx, gy = gain_wcs.world_to_pixel(wcs.pixel_to_world(x, y))
        gx, gy = np.rint(gx).astype(int), np.rint(gy).astype(int)
        supported = (gx >= 0) & (gx < gain.shape[1]) & (gy >= 0) & (gy < gain.shape[0])
        response = np.full(gx.shape, np.nan)
        response[supported] = gain[gy[supported], gx[supported]]
        return response

    row, column = np.indices(intensity.shape)
    gain_on_map = sample_gain(column, row)
    beam_arcsec = np.array([header["BMAJ"], header["BMIN"]]) * 3600
    frequency_ghz = header["RESTFREQ"] / 1e9
    # Rayleigh-Jeans brightness of the released flux-density map in K km/s.
    kelvin_per_jy_beam = 1.22212e6 / (frequency_ghz**2 * np.prod(beam_arcsec))
    area_arcsec2 = abs(np.linalg.det(wcs.pixel_scale_matrix)) * 3600**2
    conversion = 4.35 * kelvin_per_jy_beam
    coverage, details, map_rows = [], [], []

    def collect(iso, thickness, centre, kpc, rotate, sky, baryons):
        pixel_mass = conversion * area_arcsec2 * (1000 * kpc)**2
        co_sources = []
        finite = np.isfinite(intensity)
        for cutoff in GAINS:
            supported = finite & (gain_on_map >= cutoff)
            positive = supported & (intensity > 0)
            x, y = rotate(*project(wcs, centre, positive))
            co_sources.append((x, y, intensity[positive] * pixel_mass))
            if (iso, thickness) == ("1_25p5", 0.):
                map_rows.append(dict(gain=cutoff, beam_major_arcsec=beam_arcsec[0],
                                     beam_minor_arcsec=beam_arcsec[1], ghz=frequency_ghz,
                                     kelvin_per_jy_beam=kelvin_per_jy_beam,
                                     mass_positive_msun=intensity[positive].sum() * pixel_mass,
                                     mass_signed_msun=intensity[supported].sum() * pixel_mass))

        cx, cy = np.rint(wcs.world_to_pixel(centre)).astype(int)
        n = int(np.ceil(120 / (3600 * np.linalg.svd(wcs.pixel_scale_matrix, compute_uv=False).min())))
        y, x = np.mgrid[cy-n:cy+n+1, cx-n:cx+n+1]
        offset = wcs.pixel_to_world(x, y).transform_to(centre.skyoffset_frame())
        east, north = offset.lon.arcsec, offset.lat.arcsec
        radius = np.hypot(*rotate(east, north))
        assert min(radius[0].min(), radius[-1].min(), radius[:, 0].min(),
                   radius[:, -1].min()) > max(RADII) + 4
        position_angle = np.rad2deg(np.arctan2(east, north))
        gain_grid = sample_gain(x, y)
        inside = (x >= 0) & (x < intensity.shape[1]) & (y >= 0) & (y < intensity.shape[0])
        finite_grid = np.zeros(inside.shape, dtype=bool)
        finite_grid[inside] = finite[y[inside], x[inside]]
        for ring, side in product(RADII, (0, 180)):
            delta = (position_angle - PA - side + 180) % 360 - 180
            wedge = (radius >= ring - 4) & (radius < ring + 4) & (delta >= -7.5) & (delta < 7.5)
            row = dict(iso=iso, thickness=thickness, radius_arcsec=ring, side=side)
            for cutoff in GAINS:
                gain_covered = gain_grid[wedge] >= cutoff
                row[f"gain_{cutoff}"] = gain_covered.mean()
                row[f"finite_{cutoff}"] = (gain_covered & finite_grid[wedge]).mean()
            coverage.append(row)

        delta = (sky - PA + 180) % 360 - 180
        wedge = np.floor(np.round(delta / 15 + 0.5, 10)) == 0
        assert wedge.any()
        for dx, softening in product((4, 2), (8., 16.)):
            reference = controls[dx, iso, thickness, softening]
            force_fields = forces([(x, y, m / kpc**2) for x, y, m in baryons + co_sources],
                                  dx, softening)
            for cutoff, scale in [(0., 0.)] + list(product(GAINS, SCALES)):
                record = dict(dx=dx, softening=softening, iso=iso, thickness=thickness,
                              gain=cutoff, conversion_scale=scale)
                for frame, (atomic, stars, co_wide, co_inner) in zip(FRAMES, force_fields):
                    co = co_inner if cutoff == 0.5 else co_wide
                    acceleration = (atomic + scale * co)[..., None] + stars[..., None] * [0.5, 0.7]
                    left, right = acceleration[:, wedge], np.roll(acceleration, 180, axis=1)[:, wedge]
                    interval = feasible(left, right)
                    record[frame + "_lo"], record[frame + "_hi"] = interval or ("", "")
                    if scale == 0.:
                        assert interval is not None
                        np.testing.assert_allclose(interval, [float(reference[frame + suffix])
                                                              for suffix in ("_lo", "_hi")], atol=1e-10)
                    assert min(left.min(), right.min()) > 0
                    record[frame + "_worst_dex"] = abs(np.log10(left / right)).max()
                details.append(record)

    run(images, gas, ROOT / "things_light_1764163", 2, target=TARGET, collect=collect)
    assert len(details) == 224 and len(coverage) == 48 and len(map_rows) == 2
    summary = []
    for cutoff, scale in sorted({(row["gain"], row["conversion_scale"]) for row in details}):
        subset = [row for row in details if (row["gain"], row["conversion_scale"]) == (cutoff, scale)]
        assert len(subset) == len(controls)
        lo = max(row[frame + "_lo"] or 1. for row in subset for frame in FRAMES)
        hi = min(row[frame + "_hi"] or 0. for row in subset for frame in FRAMES)
        summary.append(dict(gain=cutoff, conversion_scale=scale,
                            lo=lo if lo <= hi else "", hi=hi if lo <= hi else "",
                            raw_max_dex=max(row["raw_worst_dex"] for row in subset),
                            central_max_dex=max(row["central_worst_dex"] for row in subset)))
    for name, table in (("summary", summary), ("details", details), ("coverage", coverage),
                        ("map_properties", map_rows)):
        write_csv(Path(name + ".csv"), table)
    write_csv(Path("map_manifest.csv"), [dict(file=filename, sha256=digest, url=ARCHIVE + filename)
                                        for filename, digest in FILES.items()])


if __name__ == "__main__":
    assert __debug__
    selftest()
    compare(*map(Path, sys.argv[1:]))
