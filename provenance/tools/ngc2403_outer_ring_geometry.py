"""Read the orientation of the three outer feature rings from THINGS Figure 70."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import tarfile

import numpy as np
from PIL import Image

from ngc2403_radial_contrast import contrast_weights


PANEL_SHA = "2daf272aa0ace8d1caf70f09496ca59f5d0cf288b826fac9d6d8c8f190a47a2b"
RADII = np.array([13., 15., 17.])
DISTANCE_KPC = 3200.


def dark_band(pixels, x, y_limits, ticks, degrees):
    # Retain rows with dark ink in a majority of five neighboring columns.
    # The band can include superposed ring-fit markers in the original JPEG.
    rows = np.arange(y_limits[0], y_limits[1]+1)
    dark = (pixels[rows, x-2:x+3] < 64).sum(axis=1) >= 3
    selected = rows[dark]
    if len(selected) < 2 or np.any(np.diff(selected) != 1):
        raise ValueError(f"Discontinuous or missing dark band at image column {x}")
    slope, intercept = np.polyfit(ticks, degrees, 1)
    limits = sorted(intercept+slope*np.array([selected[0]-.5, selected[-1]+.5]))
    return dict(central_deg=float(intercept+slope*np.mean(selected)), digitization_band_deg=limits,
                dark_rows=selected.tolist(), degrees_per_pixel=abs(slope))


def extract(archive, pilot):
    with tarfile.open(archive, "r:*") as source:
        raw = source.extractfile("figuur70.ps").read()
    if hashlib.sha256(raw).hexdigest() != PANEL_SHA:
        raise ValueError("Unrecognized de Blok et al. Figure 70")
    encoded = re.search(rb"\n(FFD8[0-9A-F\r\n]*FFD9)>", raw)
    with Image.open(io.BytesIO(bytes.fromhex(encoded[1].decode()))) as image:
        pixels = np.asarray(image.convert("L"))
    if pixels.shape != (756, 561):
        raise ValueError("Unexpected Figure 70 pixel grid")
    arcsec = np.rad2deg(RADII/DISTANCE_KPC)*3600
    columns = np.rint(301+arcsec*(481-301)/1000).astype(int)
    inc = [dark_band(pixels, x, (589,601), [570,585,599,614], [80,70,60,50]) for x in columns]
    pa = [dark_band(pixels, x, (652,669), [649,674,698], [130,120,110]) for x in columns]
    features = json.loads(pilot.read_text())["NGC2403"]["windows_by_halfwidth_kpc"]["2.0"]
    rings = features["observed"]["THINGS"]
    np.testing.assert_array_equal(rings["radius_kpc"], RADII)
    _, (weights,) = contrast_weights(np.log10(RADII), 1)
    def change(inclinations):
        return float(weights @ (2*np.log10(np.sin(np.deg2rad(inclinations))/np.sin(np.deg2rad(62.9)))))
    lower, upper = np.array([item["digitization_band_deg"] for item in inc]).T
    contrast = rings["contrast_dex"]
    correction = change([item["central_deg"] for item in inc])
    extrema = [contrast+change(np.where(sign*weights>0,upper,lower)) for sign in (-1,1)]
    # Hold both endpoints fixed. At the middle ring the contrast coefficient
    # is exactly one, and a fixed LOS speed varies as 1/sin(i) after projection.
    scales = {}
    for ml, models in features["fixed_models"].items():
        gap = models["QUMOND"]-models["NFW_nominal"]
        factor = 10**(gap/2)
        shift = np.rad2deg(np.arcsin(np.sin(np.deg2rad(62.9))/factor))-62.9
        scales[ml] = dict(qumond_minus_nominal_nfw_dex=gap, central_speed_fraction_change=factor-1,
                          at_things_central_speed_km_s=(factor-1)*rings["sampled_speed_km_s"][1],
                          central_inclination_shift_deg=shift)
    return dict(panel_sha256=PANEL_SHA, pilot_sha256=hashlib.sha256(pilot.read_bytes()).hexdigest(),
                radius_kpc=RADII.tolist(), radius_arcsec=arcsec.tolist(), image_columns=columns.tolist(),
                inclination=inc, position_angle=pa, figure7_contrast_dex=contrast,
                common_inclination_major_axis_contrast_dex=contrast+correction,
                common_inclination_digitization_extrema_dex=extrema,
                fixed_endpoint_equivalent_shifts_by_mass_to_light=scales)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source_archive", "pilot_summary", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    with args.output.open("x") as stream:
        json.dump(extract(args.source_archive, args.pilot_summary), stream, indent=2, allow_nan=False)
        stream.write("\n")
