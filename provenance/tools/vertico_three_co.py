"""Test CO as a velocity tracer at the same three apertures, using integrated intensity only."""
from itertools import product
from pathlib import Path
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from rar_wallaby_dr2_screen import read
from rar_wallaby_mom0_geometry import PHI, RADII, beam_width, ray_support
from vertico_viva37 import write


def measure(folder, stellar):
    inputs = Path("provenance/results")
    prior = [r for r in read(inputs/"viva37_1803469/summary.csv") if r["coverage_pass"] == "1"
             and r["unique_counterpart"] == "1" and float(r["prior_min_arcsec"]) > 120]
    stars = {r["object"]: r for r in read(stellar)}
    lines = (inputs/"vertico_viva37_inputs/geometry.tsv").read_text().splitlines()
    catalog = dict((s.split()[0], s.split("\t")[1:]) for s in lines if s.startswith(("NGC", "IC")))
    if {r["galaxy"] for r in prior} != {"NGC4383", "NGC4651", "NGC4654"}:
        raise ValueError("Target set differs from the H I selection")
    summary, cases = [], []
    for row in prior:
        name = row["galaxy"]
        ra, dec, incl, pa = catalog[name]
        star = stars[row["s4g_nearest"]]
        origins = (SkyCoord(ra, dec, unit=(u.hourangle, u.deg)), SkyCoord(float(star["ra"]), float(star["dec"]), unit="deg"))
        prefix = f"{name}_7m+tp_co21_pbcorr_round_mom0_"
        image, header = fits.getdata(folder/(prefix+"Kkms-1.fits"), header=True)
        snr, other = fits.getdata(folder/(prefix+"SN.fits"), header=True)
        wcs = WCS(header).celestial
        if image.ndim != 2 or image.shape != snr.shape or not wcs.wcs.compare(WCS(other).celestial.wcs):
            raise ValueError("Inconsistent CO intensity and S/N sky grids")
        if header["BUNIT"].strip() != "K km/s":
            raise ValueError("Unexpected integrated brightness unit")
        beam = [header["BMAJ"]*3600, header["BMIN"]*3600, header["BPA"]]
        if not (0 < beam[1] <= beam[0] and np.isfinite(beam[2])):
            raise ValueError("Missing restoring beam")
        positive = np.isfinite(image) & (image > 0)
        for threshold in (0, 3, 5):
            mask = positive if threshold == 0 else positive & np.isfinite(snr) & (snr >= threshold)
            common = np.ones((len(RADII), len(PHI)), dtype=bool)
            widest = 0.
            for (label, centre), dq, dpa in product(zip(("catalogue", "S4G"), origins), (-.05, 0., .05), (-5., 0., 5.)):
                ratio = min(1., np.cos(np.deg2rad(float(incl)))+dq)
                angle = (float(pa)+dpa) % 180
                widths, _ = beam_width(*beam, angle, ratio)
                widest = max(widest, widths.max())
                pairs = ray_support(mask, wcs, centre, ratio, angle)
                common &= pairs
                cases.append(dict(galaxy=name, min_snr=threshold, centre=label, dq=dq, dpa=dpa,
                                  **{f"mask_{r:.0f}":"".join("1" if x else "0" for x in a)
                                     for r,a in zip(RADII,pairs,strict=True)}))
            common &= common[:, ::-1].copy()
            shared = common.all(axis=0)
            viable = shared.sum() >= 7 and shared[len(PHI)//2] and 2*widest <= min(np.diff(RADII))
            summary.append(dict(galaxy=name, min_snr=threshold, sky_beam_major_arcsec=beam[0], worst_beam_arcsec=widest,
                                **{f"pairs_{r:.0f}":a.sum() for r,a in zip(RADII,common,strict=True)},
                                common_pairs=shared.sum(), major_axis=int(shared[len(PHI)//2]), viable=int(viable)))
    write("co_summary.csv", summary)
    write("co_geometries.csv", cases)


if __name__ == "__main__":
    measure(Path(sys.argv[1]), Path(sys.argv[2]))
