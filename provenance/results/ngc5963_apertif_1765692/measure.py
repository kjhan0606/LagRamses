"""Estimate an uncleaned NGC 5963 H I integral without revealing velocities."""

import json
from pathlib import Path
import sys

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np


CENTRE = SkyCoord(233.36606391881878, 56.55961289555383, unit="deg")
LINE_HZ = 1.417303e9
FIRST_CHANNELS = (130, 185, 240, 295)
PSF_CHANNELS = (184, 234, 284)
PLANES_PER_SLAB = 55


def header(path, axes):
    with path.open("rb") as stream:
        result = fits.Header.fromfile(stream)
        if stream.tell() != 8640:
            raise ValueError("Range offsets no longer match the FITS header")
    if tuple(result[f"NAXIS{i}"] for i in (1, 2, 3)) != axes or result["BITPIX"] != -32:
        raise ValueError("The binary slab dimensions or datatype differ from the source")
    return result


def beam_shape(path):
    # Apertif stores the left half of the dirty beam, including its centre.
    image = np.memmap(path, dtype=">f4", mode="r", shape=(1321, 661))
    left = np.asarray(image[628:693, 628:661], dtype=float)
    norm = left[32, 32]
    if not .5 < norm < 1.5:
        raise ValueError("Expected a normalized dirty PSF at the header reference pixel")
    psf = np.column_stack((left, left[::-1, -2::-1])) / norm
    y, x = np.mgrid[-32:33, -32:33]
    radius = np.hypot(x, y)
    core = (psf > .3) & (psf <= 1.01) & (radius <= 8)
    xy = np.column_stack((x[core]**2, 2*x[core]*y[core], y[core]**2))
    coeff, _, rank, _ = np.linalg.lstsq(xy, -2*np.log(psf[core]), rcond=None)
    eigenvalues = np.linalg.eigvalsh([[coeff[0], coeff[1]], [coeff[1], coeff[2]]])
    if rank != 3 or np.any(eigenvalues <= 0):
        raise ValueError("Could not fit a positive Gaussian beam core")
    widths = 6*np.sqrt(8*np.log(2)/eigenvalues)
    return dict(core_fwhm_arcsec=widths.tolist(), core_fit_pixels=int(core.sum()),
                peak_abs_sidelobe_48_to_192_arcsec=float(np.max(np.abs(psf[(radius >= 8) & (radius <= 32)]))))


def measure(data):
    image_header = header(data / "image.header.fits", (661, 661, 1218))
    beam_header = header(data / "beam.header.fits", (661, 1321, 1218))
    if (image_header["BUNIT"].strip().upper() != "JY/BEAM"
            or not np.isclose(image_header["CRVAL3"], beam_header["CRVAL3"], atol=100, rtol=0)
            or image_header["CDELT3"] != beam_header["CDELT3"]):
        raise ValueError("Unexpected spectral registration or intensity units")
    wcs = WCS(image_header, naxis=[1, 2])
    cx, cy = (float(i) for i in wcs.world_to_pixel(CENTRE))
    x0, y0 = round(cx)-64, round(cy)-64
    if not (0 <= x0 and x0+128 <= 661 and 0 <= y0 and y0+128 <= 661):
        raise ValueError("The diagnostic sky patch falls outside the primary image")
    crop = np.s_[y0:y0+128, x0:x0+128]
    sub = wcs.slice(crop)
    frames = []
    for first in FIRST_CHANNELS:
        slab = np.memmap(data / f"image_{first}.f32be", dtype=">f4", mode="r",
                         shape=(PLANES_PER_SLAB, 661, 661))
        frames.append(np.array(slab[:, crop[0], crop[1]], dtype=float))
    cube = np.concatenate(frames)
    chan = FIRST_CHANNELS[0] + np.arange(len(cube))
    step_hz = image_header["CDELT3"]
    frequencies = image_header["CRVAL3"] + (chan+1-image_header["CRPIX3"])*step_hz
    delta_mhz = (frequencies-LINE_HZ)/1e6
    finite_fraction = np.isfinite(cube).mean(axis=(1, 2))
    in_baseline = (abs(delta_mhz) >= .90) & (abs(delta_mhz) <= 1.23)
    in_line = abs(delta_mhz) <= .75
    sampled = finite_fraction >= .95
    side = in_baseline & sampled
    if min(np.count_nonzero(side & (delta_mhz < 0)), np.count_nonzero(side & (delta_mhz > 0))) < 16:
        raise ValueError(f"Insufficient baseline after the data coverage cut: "
                         f"{int((side & (delta_mhz < 0)).sum())} lower, "
                         f"{int((side & (delta_mhz > 0)).sum())} upper channels")
    usable = np.isfinite(cube[(in_line | in_baseline) & sampled]).all(axis=0)
    if usable.mean() < .90:
        raise ValueError(f"Common spatial coverage is only {usable.mean():.3f}")
    design = np.column_stack((np.ones(len(cube)), delta_mhz))
    coeff, _, _, _ = np.linalg.lstsq(design[side], cube[side][:, usable], rcond=None)
    residual = cube[:, usable] - design @ coeff
    pixels = np.indices(usable.shape)
    distance_arcsec = sub.pixel_to_world(pixels[1], pixels[0]).separation(CENTRE).arcsec[usable]
    blank = (distance_arcsec >= 250) & (distance_arcsec < 350)
    centre = distance_arcsec < 120
    channel_width = 299792.458 * step_hz / LINE_HZ
    info = dict(
        target_frequency_hz=LINE_HZ, channel_width_km_s=channel_width,
        input_channels=[int(chan[0]), int(chan[-1])],
        baseline_channels=int(side.sum()), usable_fraction=float(usable.mean()),
        flagged_baseline_channels=int((in_baseline & ~sampled).sum()),
        blank_sky_median_channel_rms_mJy_per_dirty_beam=float(np.median(np.std(residual[side][:, blank], axis=1))*1e3),
        beam={str(k): beam_shape(data / f"beam_{k}.f32be") for k in PSF_CHANNELS},
        integrals={},
    )
    for limit in (.55, .75):
        requested = abs(delta_mhz) <= limit
        on = requested & sampled
        if np.count_nonzero(on) < .8 * np.count_nonzero(requested):
            raise ValueError(f"More than 20 per cent of the {limit} MHz line window is missing")
        integrated = residual[on].sum(axis=0)*channel_width
        background = integrated[blank]
        sky_median = float(np.median(background))
        sky_mad = float(1.4826*np.median(abs(background-sky_median)))
        label = str(round(limit*100))
        info["integrals"][label] = dict(
            line_halfwidth_mhz=limit, line_channels=int(on.sum()),
            missing_line_channels=int((requested & ~sampled).sum()),
            central_peak_jy_beam_km_s=float(np.max(integrated[centre])),
            blank_median_jy_beam_km_s=sky_median, blank_mad_jy_beam_km_s=sky_mad,
            central_pixels_above_five_blank_mad=int(np.count_nonzero(integrated[centre] > sky_median+5*sky_mad)),
        )
        output = np.full(usable.shape, np.nan, dtype="f4")
        output[usable] = integrated
        out_header = sub.to_header()
        out_header["BUNIT"] = "Jy/beam km/s"
        out_header["HISTORY"] = "Dirty beam, no CLEAN or primary beam correction."
        fits.writeto(f"dirty_moment0_{label}.fits", output, out_header)
    Path("summary.json").write_text(json.dumps(info, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    measure(Path(sys.argv[1]))
