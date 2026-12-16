"""Forward project fixed DDO 154 forces into the observed H I channel grid."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.signal import fftconvolve
from scipy.special import ndtr, roots_laguerre

from ddo154_beam_match import matching_kernel, sky_covariance
from ddo154_cube_noise import inspect
from ngc2403_matched_soliton import matched_core, nfw_halo
from rar_ring_projection import G

CENTER = SkyCoord("12h54m06.2s", "+27d09m02s", frame="icrs")
SYSTEMIC = 375.2
INC, PA = np.deg2rad([67.9, 226.1])
MODELS = ("iorio", "qumond", "nfw", "soliton")


def psf(beam, matrix):
    inverse = np.linalg.inv(matrix)
    cov = inverse @ sky_covariance(beam) @ inverse.T
    radius = int(np.ceil(7*np.sqrt(np.linalg.eigvalsh(cov)[-1])))
    dy, dx = np.mgrid[-radius:radius+1, -radius:radius+1]
    offsets = np.stack([dx, dy], axis=-1)
    kernel = np.exp(-.5*np.sum((offsets @ np.linalg.inv(cov))*offsets, axis=-1))
    return kernel / kernel.sum()


def registered_profiles(root, obs):
    result = {}
    s = json.loads((root / "comparison.json").read_text())
    kpc_arcsec = s["distance_mpc"] * 1000 * np.pi / 648000
    r_native = obs[:, 0] * kpc_arcsec
    # Include the original samples explicitly in the dense interpolator.
    r = np.union1d(r_native, np.linspace(0, r_native[-1], 2601))
    with (root / "rings.csv").open() as stream:
        rows = [row for row in csv.DictReader(stream) if row["model"] == "m22_1"
                and int(row["box_kpc"]) == 64 and int(row["mesh"]) == 1024]
    for anchor, halo in s["halos"].items():
        nfw, _, _ = nfw_halo(halo)
        core = s["models"][anchor]["m22_1"]
        match, soliton = matched_core(halo, core["core_kpc"])
        np.testing.assert_allclose(core["join_kpc"], match["join_kpc"], rtol=5e-12, atol=0)
        v2_dm = [np.r_[0, G * mass(r[1:]) / r[1:]] for mass in (nfw, soliton)]
        for height in (.2, .65):
            selected = sorted((a for a in rows if a["anchor"] == anchor and float(a["gas_height_kpc"]) == height),
                              key=lambda a: float(a["arcsec"]))
            tab = np.array([[float(a[key]) for key in ("arcsec", "vbar", "vqumond", "vnfw", "vsoliton")]
                            for a in selected]).T
            np.testing.assert_array_equal(tab[0], obs[:, 0])
            bar = np.interp(r, np.r_[0, r_native], np.r_[0, tab[1]])
            qu = np.interp(r, np.r_[0, r_native], np.r_[0, tab[2]])
            total = [qu, *(np.sqrt(bar**2+d) for d in v2_dm)]
            for speed, prior in zip(total, tab[2:], strict=True):
                np.testing.assert_allclose(speed[np.searchsorted(r, r_native)], prior, rtol=5e-12, atol=0)
            va = np.interp(r, np.r_[0, r_native], np.r_[0, obs[:, 4]])
            if any(np.any(vc[1:] < va[1:]) for vc in total):
                raise ValueError("Pressure support exceeds model circular speed")
            curves = [np.interp(r, np.r_[0, r_native], np.r_[0, obs[:, 2]]),
                      *(np.sqrt(vc**2-va**2) for vc in total)]
            result[anchor, height] = r / kpc_arcsec, curves
    return kpc_arcsec, result


def emission(x, y, obs, height_arcsec, direction, radius, curves, edges, nodes):
    shape = (len(edges)-1, *x.shape)
    output = np.zeros((len(curves), *shape))
    for z, weight in nodes:
        # For an exponential layer, the paired Laguerre weights integrate the
        # vertical emission. The same midplane rotation law is applied at all z.
        yd = (y - z*height_arcsec*np.sin(INC))/np.cos(INC)
        rad = np.hypot(x, yd)
        axis = np.divide(direction*x*np.sin(INC), rad, out=np.zeros_like(rad), where=rad>0)
        flux = weight * np.interp(rad, obs[:, 0], obs[:, 10], right=0)
        dispersion = np.interp(rad, obs[:, 0], obs[:, 8])
        for model, speed in zip(output, curves, strict=True):
            centre = SYSTEMIC + axis*np.interp(rad, radius, speed)
            cdf = ndtr((edges[:, None, None]-centre)/dispersion)
            model += (cdf[:-1]-cdf[1:])*flux
    return output


def aperture(axis, cross, centre):
    return (axis-centre)**2 + cross**2 <= 3.75**2


def summarize(cube, model_cubes, pixels, velocity, widths):
    data_spectrum = (cube[:, pixels]*widths[:, None]).mean(axis=1)
    spectra = [data_spectrum, *(m[:, pixels].mean(axis=1) for m in model_cubes)]
    centroids = [float(velocity @ s / s.sum()) for s in spectra]
    norm = lambda a: a / a.sum()
    errors = [float(np.sqrt(np.mean((norm(s)-norm(data_spectrum))**2))) for s in spectra[1:]]
    return centroids, errors, spectra


def run(maps, order=12, *, profile_set=None, models=MODELS, contrast=("soliton", "nfw")):
    here = Path.cwd()
    obs = np.loadtxt(here / "iorio.txt")
    if profile_set is None:
        profile_set = registered_profiles(here, obs)
    kpc_arcsec, kinematics = profile_set
    upper, lower = (models.index(name)+1 for name in contrast)
    metadata = inspect(maps)
    vel_all = np.asarray(metadata["velocity_kms"])
    edges_all = np.asarray(metadata["edges_kms"])
    use = np.flatnonzero(abs(vel_all-SYSTEMIC) <= 72)
    vel, edges = vel_all[use], edges_all[use[0]:use[-1]+2]
    widths = -np.diff(edges)
    free = (abs(vel_all-SYSTEMIC)>=90) & (abs(vel_all-SYSTEMIC)<=115)
    z, w = roots_laguerre(order)
    rows, spectra = [], []
    target = [15/3600, 15/3600, 0]
    for record in metadata["files"]:
        with fits.open(maps / record["file"], memmap=True) as hdul:
            wcs = WCS(hdul[0].header).celestial
            matrix = wcs.pixel_scale_matrix
            cx, cy = np.rint(wcs.world_to_pixel(CENTER)).astype(int)
            iy, ix = np.mgrid[cy-72:cy+73, cx-72:cx+73]
            sky = wcs.pixel_to_world(ix, iy).transform_to(CENTER.skyoffset_frame())
            east, north = sky.lon.arcsec, sky.lat.arcsec
            major = east*np.sin(PA) + north*np.cos(PA)
            minor = east*np.cos(PA) - north*np.sin(PA)
            fitmask = (abs(major)>=50) & (abs(major)<=80) & (abs(minor)<=9)
            observed = np.asarray(hdul[0].data[0, :, cy-72:cy+73, cx-72:cx+73], dtype=float)
        if not np.isfinite(observed).all():
            raise ValueError("Nonfinite observed voxel in central cutout")
        beam = record["beam_deg"]
        label = "robust_native"
        if "_NA_" in record["file"]:
            kernel, _ = matching_kernel(beam, target, matrix)
            observed = fftconvolve(observed, kernel[None], mode="same", axes=(-2, -1))
            beam, label = target, "natural_15arcsec"
        observed = observed - observed[free].mean(axis=0)
        observed = observed[use]
        obs_int = widths @ observed[:, fitmask].sum(axis=1)
        if obs_int <= 0:
            raise ValueError("Missing outer reference flux")
        sense = float(np.sign(np.sum(major[fitmask]*(observed[:, fitmask].T @ (widths*(vel-SYSTEMIC))))))
        if not sense:
            raise ValueError("Cannot anchor the rotation sense in the outer aperture")
        kernel = psf(beam, matrix)[None]
        for (anchor, height), (radius, curves) in kinematics.items():
            for tracer in ((.10, .20) if height == .2 else (.65,)):
                cube = emission(major, minor, obs, tracer/kpc_arcsec, sense, radius, curves, edges,
                                list(zip(np.r_[-z, z], np.r_[w, w]/2, strict=True)))
                blurred = [fftconvolve(c, kernel, mode="same", axes=(-2, -1)) for c in cube]
                for angle in (-45, -30, -15, 15, 30, 45):
                    pixels = aperture(major, minor, angle)
                    c0, _, _ = summarize(observed, cube, pixels, vel, widths)
                    c, errors, profile = summarize(observed, blurred, pixels, vel, widths)
                    if min(p.sum() for p in profile) <= 0:
                        raise ValueError("Nonpositive aperture line flux")
                    shift0 = c0[upper]-c0[lower]
                    shift = c[upper]-c[lower]
                    group = dict(beam=label, anchor=anchor, force_height_kpc=height, tracer_height_kpc=tracer,
                                 major_arcsec=angle)
                    rows.append(dict(**group, rotation_sense=sense, pixels=int(pixels.sum()),
                                     intrinsic_delta_kms=shift0, observed_delta_template_kms=shift,
                                     observed_centroid_kms=c[0], **{f"{m}_centroid_kms": v for m, v in zip(models,c[1:],strict=True)},
                                     **{f"{m}_normalized_profile_rms": e for m, e in zip(models,errors,strict=True)}))
                    for i, v in enumerate(vel):
                        spectra.append(dict(**group, velocity_kms=v,
                            **{m: p[i]/p.sum() for m,p in zip(("data", *models),profile,strict=True)}))
    for name, entries in (("apertures.csv",rows),("spectra.csv",spectra)):
        with (here / name).open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(entries[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(entries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("maps", type=Path)
    parser.add_argument("--order", type=int, default=12)
    args = parser.parse_args()
    run(args.maps, args.order)
