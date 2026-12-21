"""Measure angular coverage of four preselected SPARC rings on integrated H I images."""
import csv
import re
import sys
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def measure(directory, tables, output):
    galaxy, = [row for row in rows(tables / "hosts.csv")
               if row["name"] == "NGC0247" and row["subset"] == "outer"]
    selection, = [row for row in rows(tables / "best.csv")
                  if row["name"] == "NGC0247" and row["minimum_beam"] == "6"]
    radii = sorted(float(selection[key]) for key in "abcd")
    distance = 1000 * float(galaxy["d"])
    inclination = float(galaxy["inc"])
    uncertainty = float(galaxy["err_inc"])
    angular = np.rad2deg(np.array(radii) / distance) * 3600
    gap = min(np.diff(angular))
    phot, = rows(directory / "s4g.csv")
    assert phot["object"] == "NGC0247"
    center = SkyCoord(float(phot["ra"]), float(phot["dec"]), unit="deg")
    phase = np.arange(720) * (2 * np.pi / 720)
    records = []
    for weight in ("nat", "rob"):
        path = directory / f"VLA-ANGST_HI_NGC247-{weight}-Mom0.fits.gz"
        with fits.open(path, memmap=False) as hdus:
            hdu, = hdus
            assert hdu.header["BUNIT"].strip() == "JY/B*M/S"
            assert hdu.header["OBJECT"].strip().replace(" ", "") in ("NGC247", "NGC0247")
            data = hdu.data.squeeze()
            assert data.shape == (2048, 2048)
            wcs = WCS(hdu.header, naxis=2)
            history = "\n".join(hdu.header["HISTORY"])
            matches = re.findall(r"CLEAN\s+BMAJ=\s*([\d.E+-]+)\s+BMIN=\s*([\d.E+-]+)\s+BPA=\s*([\d.E+-]+)", history)
            major, minor, bpa = map(float, matches[-1])
            major *= 3600
            minor *= 3600
            reference = (9.0, 6.2, 10.5) if weight == "nat" else (6.5, 4.8, 12.7)
            np.testing.assert_allclose([major, minor, bpa], reference, atol=.055, rtol=0)
            for isophote in ("25p5", "26p5"):
                pa = float(phot["pa1_" + isophote])
                assert np.isfinite(pa) and abs(pa) <= 360
                for inc in (inclination - uncertainty, inclination, inclination + uncertainty):
                    cosi = np.cos(np.deg2rad(inc))
                    angle = np.deg2rad(bpa - pa)
                    rotation = np.array([[np.cos(angle), -np.sin(angle)],
                                         [np.sin(angle), np.cos(angle)]])
                    stretch = np.diag([1., 1 / cosi])
                    beam = np.linalg.svd(stretch @ rotation @ np.diag([major, minor]),
                                         compute_uv=False)[0]
                    for radius, size in zip(radii, angular):
                        x = size * np.cos(phase)
                        y = size * cosi * np.sin(phase)
                        offsets = center.directional_offset_by(pa * u.deg + np.arctan2(y, x) * u.rad,
                                                               np.hypot(x, y) * u.arcsec)
                        ix, iy = np.rint(wcs.world_to_pixel(offsets)).astype(int)
                        inside = (ix >= 0) & (ix < data.shape[1]) & (iy >= 0) & (iy < data.shape[0])
                        samples = np.full(len(ix), np.nan)
                        samples[inside] = data[iy[inside], ix[inside]]
                        records.append(dict(weight=weight, isophote=isophote, pa_deg=pa, inc_deg=inc,
                                            r_kpc=radius, gap_beams=gap / beam,
                                            in_image=inside.mean(), finite=np.isfinite(samples).mean(),
                                            positive=(np.isfinite(samples) & (samples > 0)).mean()))
    with output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


if __name__ == "__main__":
    measure(*(Path(arg) for arg in sys.argv[1:]))
