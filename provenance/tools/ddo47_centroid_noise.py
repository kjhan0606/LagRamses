"""Inject a fixed line into off-source LITTLE THINGS spectra and measure centroid errors."""
import argparse
import csv
import itertools
from pathlib import Path

import numpy as np
from astropy.io import fits


def offsets(header, axis):
    # Equal steps of 15 arcsec in the disc plane at PA 310 deg and i=37.4 deg.
    angle = np.deg2rad(310 + (90 if axis == "minor" else 0))
    step = 15 * (np.cos(np.deg2rad(37.4)) if axis == "minor" else 1)
    radius = np.arange(7) * step
    return np.rint([radius * np.sin(angle) / (3600 * header["CDELT1"]),
                    radius * np.cos(angle) / (3600 * header["CDELT2"])]).astype(int)


def samples(centroid, dx, dy):
    h, w = centroid.shape
    yy, xx = np.mgrid[-dy.min():h-dy.max():3, -dx.min():w-dx.max():3]
    points = centroid[yy.ravel()[:, None] + dy, xx.ravel()[:, None] + dx]
    valid = np.isfinite(points).all(axis=1)
    return points[valid], int((~valid).sum())


def measure(directory, beam):
    name = f"DDO47_{beam}"
    with fits.open(directory / "noise_cubes" / f"{name}_ICL001.FITS") as cube, \
         fits.open(directory / f"{name}_X0_P_R.FITS") as mom:
        h = cube[0].header
        for key in ("NAXIS1", "NAXIS2", "CTYPE1", "CTYPE2", "CRVAL1", "CRVAL2",
                    "CRPIX1", "CRPIX2", "CDELT1", "CDELT2", "CROTA1", "CROTA2"):
            assert h[key] == mom[0].header[key], key
        assert h["NAXIS1"] == h["NAXIS2"] == 1024 and h["NAXIS3"] == 107
        assert h["CTYPE3"] == "FELO-HEL" and h["BUNIT"].strip().upper() == "JY/BEAM"
        assert h["CROTA1"] == h["CROTA2"] == 0
        u = np.arange(-9, 10) * (h["CDELT3"] / 1000)
        line = np.exp(-0.5 * (u / 8.0)**2)
        np.testing.assert_allclose(line @ u, 0, atol=1e-12)
        for y, x in itertools.product((96, 800), repeat=2):
            ys, xs = slice(y, y + 128), slice(x, x + 128)
            moment = np.squeeze(mom[0].data)[ys, xs]
            emission = np.isfinite(moment) & (moment != 0)
            if emission.mean() > .01:
                raise ValueError(f"Off-source box intersects integrated emission at {y}, {x}")
            for channel in (17, 41, 65, 89):
                spectra = cube[0].data[0, channel-9:channel+10, ys, xs].astype(float)
                spectra[:, emission] = np.nan
                noise = np.nanstd(spectra, ddof=1)
                assert np.isfinite(noise) and noise > 0
                for snr in (5, 10):
                    signal = spectra + (snr * noise * line)[:, None, None]
                    flux = signal.sum(axis=0)
                    centroid = np.divide(np.einsum("c,cyx->yx", u, signal), flux,
                                         out=np.full_like(flux, np.nan), where=flux > 0)
                    for axis in ("major", "minor"):
                        dx, dy = offsets(h, axis)
                        pts, rejected = samples(centroid, dx, dy)
                        assert len(pts) > 100
                        cov = np.cov(pts.T)
                        sd = np.sqrt(cov.diagonal())
                        cor = cov / np.outer(sd, sd)
                        np.linalg.cholesky(cov)
                        key = f"{beam}_{y}_{x}_{channel}_{snr}_{axis}"
                        yield key, cov, dict(beam=beam, y=y, x=x, channel=channel,
                            snr=snr, axis=axis, placements=len(pts), rejected=rejected,
                            masked_pixels=emission.sum(), noise_mJy_beam=1000*noise,
                            mean_centroid_kms=pts.mean(), median_sd_kms=np.median(sd),
                            adjacent_rho=np.median(cor.diagonal(1)))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("data", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    mats, rows = {}, []
    for weighting in ("NA", "R"):
        for key, matrix, row in measure(args.data, weighting):
            mats[key] = matrix
            rows.append(row)
    assert len(rows) == len(mats) == 128
    with (args.output / "summary.csv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    np.savez_compressed(args.output / "cov_kms2.npz", **mats)
