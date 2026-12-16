"""Compare independent VLA and ASKAP intensity support in fixed NGC 4808 apertures."""
import csv
from itertools import product
from pathlib import Path
import sys

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from rar_wallaby_mom0_geometry import RADII, beam_width, geometry, ray_support, read
from rar_wallaby_resolution_support import load

root = Path("/home/kjhan/BackUP/rar/data")
results = Path("provenance/results")
viva = root / "vertico/ngc4808"
prefix = "NGC4808_viva_hi_15as_np_round_reproj_mom0"
image, header = fits.getdata(viva / f"{prefix}_Jyb-1kms-1.fits", header=True)
snr, snr_header = fits.getdata(viva / f"{prefix}_SN.fits", header=True)
wcs = WCS(header).celestial
if (image.ndim != 2 or image.shape != snr.shape or header["BUNIT"] != "K km/s"
        or not wcs.wcs.compare(WCS(snr_header).celestial.wcs)):
    raise ValueError("Incompatible VIVA intensity and S/N maps")
source, = [r for r in read(results / "rar_wallaby_dr2_screen_1765059/screen.csv") if r["s4g"] == "NGC4808"]
star, = [r for r in read(root / "mhongoose/w1_screen/s4g.csv") if r["object"] == "NGC4808"]
hi = SkyCoord(float(source["ra"]), float(source["dec"]), unit="deg")
optical = SkyCoord(float(star["ra"]), float(star["dec"]), unit="deg")
meta, = [r for r in read(results / "wallaby_dr2_mom0_inputs/files.csv") if r["s4g"] == "NGC4808"]
_, high_wcs, _, high_support, q0, pa0 = load(meta, root / "wallaby/dr2_mom0", hi)
component, _, _, _ = geometry(image, wcs, hi)
beam = tuple(3600. * float(header[k]) for k in ("BMAJ", "BMIN")) + (float(header["BPA"]),)
print("VIVA BMAJ, BMIN, BPA", *beam)

rows = []
for (center, sky), dq, dpa in product((("H_I_catalogue", hi), ("S4G", optical)),
                                      (-.05, 0., .05), (-5., 0., 5.)):
    q, pa = min(q0 + dq, 1.), pa0 + dpa
    high = ray_support(high_support, high_wcs, sky, q, pa)
    widths, _ = beam_width(*beam, pa, q)
    for sn_min in (0., 3., 5.):
        mask = component if sn_min == 0 else component & np.isfinite(snr) & (snr >= sn_min)
        alternate = ray_support(mask, wcs, sky, q, pa)
        beams_ok = 2 * widths <= np.min(np.diff(RADII))
        for rad, askap, vla in zip(RADII, high, alternate, strict=True):
            rows.append(dict(center=center, dq=dq, dpa_deg=dpa, radius_arcsec=rad,
                             min_viva_snr=sn_min, askap_pairs=int(askap.sum()), viva_pairs=int(vla.sum()),
                             viva_only=int((vla & ~askap).sum()),
                             viva_only_two_beams=int((vla & ~askap & beams_ok).sum()),
                             min_viva_disc_fwhm_arcsec=float(widths.min()),
                             max_viva_disc_fwhm_arcsec=float(widths.max())))
with Path(sys.argv[1]).open("x", newline="") as stream:
    writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
