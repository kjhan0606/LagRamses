"""Recover a known natural-beam profile from a synthetic signed robust map."""

import csv
import json
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "provenance/tools"))
import ddo52_hi_common_beam as common
from ddo52_baryon_inputs import CENTER, measure


def test_signed_gaussian_sources():
    factor = 8 * np.log(2)
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---SIN", "DEC--SIN"]
    n = 448
    w.wcs.crpix = [(n + 1) / 2] * 2
    w.wcs.crval = [CENTER.ra.deg, CENTER.dec.deg]
    w.wcs.cdelt = [-1.5 / 3600, 1.5 / 3600]
    y, x = np.indices((n, n))
    middle = (n - 1) / 2
    coords = np.stack((-(x - middle) * 1.5, (y - middle) * 1.5), axis=-1)
    angles = np.arange(9., 109., 9.)
    edges = np.r_[angles - 4.5, angles[-1] + 4.5]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        metadata, rings = [], []
        for name, major, minor, pa in [(common.NATURAL, 12., 7., 73.), (common.ROBUST, 7., 5., 66.)]:
            header = w.to_header()
            header["OBJECT"], header["BUNIT"] = "DDO52", "JY/B*M/S"
            header["HISTORY"] = f"CLEAN BMAJ={major/3600:.14E} BMIN={minor/3600:.14E} BPA={pa}"
            # Evaluate continuous elliptical Gaussians analytically in sky coordinates.
            angle = np.deg2rad(90 - pa)
            rot = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
            beam = rot @ np.diag([major**2, minor**2]) @ rot.T / factor
            sky = np.zeros(x.shape)
            for centre, sigmas, amplitude in [((9, -12), (30, 42), 8.), ((-56, 17), (6, 10), -0.2)]:
                cov = np.diag(np.square(sigmas)) + beam
                delta = coords - centre
                sky += (amplitude / (2*np.pi*np.sqrt(np.linalg.det(cov)))
                        * np.exp(-0.5 * np.einsum("...i,ij,...j->...", delta, np.linalg.inv(cov), delta)))
            assert sky.min() < 0
            image = sky * 1000 * np.pi * major * minor / (4*np.log(2))
            path = root / name
            fits.writeto(path, image, header)
            meta, rows = measure(path, angles, edges)
            metadata.append(meta)
            rings.extend(rows)
        (root / "ddo52_maps.json").write_text(json.dumps(metadata))
        with (root / "ddo52_rings.csv").open("w") as stream:
            writer = csv.DictWriter(stream, fieldnames=rings[0])
            writer.writeheader()
            writer.writerows(rings)
        with patch.object(common, "ARCHIVE", root):
            result = common.measure(root)
        profiles = result["sigma_hi_msun_pc2"]
        np.testing.assert_allclose(profiles["robust_at_natural_beam"], profiles["natural"], rtol=1e-7)
        assert abs(result["robust_minus_natural_native_dex"]) > 1e-4
        assert abs(result["robust_minus_natural_common_beam_dex"]) < 1e-7


if __name__ == "__main__":
    test_signed_gaussian_sources()
