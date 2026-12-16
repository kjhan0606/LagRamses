"""Estimate pressure sensitivity using VLA-ANGST integrated H I maps only."""

import argparse
from hashlib import sha256
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from vla_angst_metadata import read_csv, write_csv


RADII = (40, 72, 104)
SIGMAS = (8, 12)  # Illustrative constant dispersions, not measurements.


def annular_means(radius, image, centers, fill):
    surface = []
    footprint = []
    for center in centers:
        inside = np.abs(radius - center) < 4
        values = image[inside]
        valid = np.isfinite(values)
        if not valid.any():
            raise ValueError(f"Empty annulus at {center} arcsec")
        footprint.append(np.mean(valid))
        surface.append(values[valid].sum() / (len(values) if fill else np.count_nonzero(valid)))
    if np.any(np.asarray(surface) <= 0):
        raise ValueError("Cannot calculate a logarithmic gradient for nonpositive surface density")
    return np.array(surface), min(footprint)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("maps", type=Path)
    parser.add_argument("metadata", type=Path)
    parser.add_argument("beams", type=Path)
    parser.add_argument("registry", type=Path)
    parser.add_argument("forces", type=Path)
    args = parser.parse_args()

    screen = {row["name"].replace(" ", ""): row for row in read_csv(args.metadata / "screen.csv")}
    geometries = {row["object"]: row for row in read_csv(args.metadata / "s4g_geometry.csv")}
    beams = read_csv(args.beams)
    products = {row["file"]: row["sha256"] for row in read_csv(args.registry)}
    forces = read_csv(args.forces)
    rows = []
    for name in ("DDO99", "DDO190"):
        galaxy = screen[name]
        geo = geometries[galaxy["s4g_name"]]
        center = SkyCoord(float(geo["ra"]), float(geo["dec"]), unit="deg")
        beam, = [b for b in beams if b["name"] == galaxy["name"]
                 and (b["weighting"], b["isophote"], b["thickness"]) == ("natural", "1_25p5", "0.2")]
        pa = np.deg2rad(float(beam["pa_deg"]))
        axis_ratio = float(beam["axis"])
        for weighting in ("nat", "rob"):
            filename = f"VLA-ANGST_HI_{name}-{weighting}-Mom0.fits.gz"
            source = args.maps / filename
            if sha256(source.read_bytes()).hexdigest() != products[filename]:
                raise ValueError(f"Unexpected integrated H I image {source}")
            array, header = fits.getdata(source, header=True)
            image = array[0, 0].astype(float)
            wcs = WCS(header, naxis=2)
            iy, ix = np.indices(image.shape)
            xy = wcs.pixel_to_world(ix, iy).transform_to(center.skyoffset_frame())
            east, north = xy.lon.arcsec, xy.lat.arcsec
            radius = np.hypot(east*np.sin(pa) + north*np.cos(pa),
                              (east*np.cos(pa) - north*np.sin(pa))/axis_ratio)
            for r in RADII:
                for spacing in (8, 16):
                    radii = np.array([r-spacing, r, r+spacing])
                    for fill in (False, True):
                        profile, min_coverage = annular_means(radius, image, radii, fill)
                        slope = float(np.log(profile[2]/profile[0])/np.log(radii[2]/radii[0]))
                        for ml in ("0.5", "0.7"):
                            model, = [v for v in forces if v["name"] == name and v["ml"] == ml
                                      and int(v["arcsec"]) == r and int(v["sky"]) == 0]
                            q, n = (float(model[k]) for k in ("vq", "vnfw"))
                            contrast = q*q-n*n
                            for sigma in SIGMAS:
                                correction = sigma**2*slope
                                q2, n2 = q*q+correction, n*n+correction
                                finite_streaming = min(q2, n2) > 0
                                rows.append(dict(name=name, weight=weighting, r_arcsec=r, ml=ml,
                                                 spacing_arcsec=spacing, blank_as_zero=int(fill),
                                                 min_coverage=min_coverage, slope=slope,
                                                 sigma_km_s=sigma, correction_km2_s2=correction,
                                                 delta_gravity_km2_s2=contrast,
                                                 abs_pressure_over_abs_gravity=abs(correction/contrast),
                                                 sigma_equal_km_s=np.sqrt(abs(contrast/slope)) if slope else None,
                                                 delta_velocity_km_s=q-n,
                                                 delta_streaming_km_s=(np.sqrt(q2)-np.sqrt(n2))
                                                 if finite_streaming else None))
    write_csv(Path("pressure.csv"), rows)


if __name__ == "__main__":
    main()
