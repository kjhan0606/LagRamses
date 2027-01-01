"""Reconstruct Group 434 CDM and FDM forces on common periodic meshes."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.fft import rfftn

from fdm_timestep_convergence import poisson_force
from rar_zoom_source import extract

LEVEL = 8
EDGES = (0., 1., 2., 4., 8., 16., np.inf)
COSMOLOGY = ("aexp", "boxlen_ini", "h0", "omega_m", "omega_b", "omega_l")


def snapshot_header(path):
    with h5py.File(path, "r") as handle:
        attrs = handle["header"].attrs
        header = {key: float(attrs[key].item()) for key in COSMOLOGY}
        header.update({key: int(attrs[key].item())
                       for key in ("nstep_coarse", "levelmin", "nlevelmax")})
    return header


def force_bands(wave, cdm, box):
    n = wave.shape[1]
    k_xy = 2 * np.pi * np.fft.fftfreq(n) * n / box
    k_z = 2 * np.pi * np.fft.rfftfreq(n) * n / box
    magnitude = np.sqrt(k_xy[:, None, None]**2 + k_xy[None, :, None]**2 + k_z**2)
    shell = np.searchsorted(EDGES, magnitude, side="right") - 1
    multiplicity = np.full(k_z.size, 2.)
    multiplicity[[0, -1]] = 1.
    power = np.zeros((len(EDGES) - 1, 4))
    for wave_axis, cdm_axis in zip(wave, cdm, strict=True):
        wave_k = rfftn(wave_axis, workers=2)
        cdm_k = rfftn(cdm_axis, workers=2)
        products = (np.abs(wave_k)**2, np.abs(cdm_k)**2,
                    (wave_k * cdm_k.conj()).real, np.abs(cdm_k - wave_k)**2)
        for column, product in enumerate(products):
            power[:, column] += np.bincount(shell.ravel(),
                                             weights=(product * multiplicity).ravel(),
                                             minlength=len(power))
    np.testing.assert_allclose(power.sum(axis=0) / n**3,
                               [np.sum(wave**2), np.sum(cdm**2), np.sum(wave * cdm),
                                np.sum((cdm - wave)**2)], rtol=1e-10)
    return [
        dict(k_h_Mpc=[lo, hi if np.isfinite(hi) else None],
             fdm_force_variance_fraction=wave_power / power[:, 0].sum(),
             cdm_to_fdm_rms=np.sqrt(cdm_power / wave_power),
             cross_correlation=cross / np.sqrt(cdm_power * wave_power),
             relative_rms_difference=np.sqrt(difference / wave_power))
        for lo, hi, (wave_power, cdm_power, cross, difference)
        in zip(EDGES[:-1], EDGES[1:], power, strict=True)
        if wave_power > 0 and cdm_power > 0
    ]


def force_comparison(wave_gas, wave_dark, cdm_gas, cdm_dark, header):
    n = len(wave_gas)
    density_per_mass = n**3 / (wave_gas.sum() + wave_dark.sum())
    wave = poisson_force((wave_gas + wave_dark) * density_per_mass, header)
    cdm = poisson_force((cdm_gas + cdm_dark) * density_per_mass, header)
    difference = cdm - wave
    gas_difference = poisson_force((cdm_gas - wave_gas) * density_per_mass, header)
    norm = np.linalg.norm(wave)
    return dict(mesh=n, relative_rms_difference=np.linalg.norm(difference) / norm,
                cdm_to_fdm_rms=np.linalg.norm(cdm) / norm,
                gas_force_difference_over_total_fdm=np.linalg.norm(gas_difference) / norm,
                dark_force_difference_over_total_fdm=np.linalg.norm(difference - gas_difference) / norm,
                bands=force_bands(wave, cdm, header["boxlen_ini"]))


def compare(wave, cdm, hjm):
    wave_header, cdm_header = snapshot_header(wave), snapshot_header(cdm)
    np.testing.assert_allclose([wave_header[key] for key in COSMOLOGY],
                               [cdm_header[key] for key in COSMOLOGY], rtol=1e-7, atol=0.)
    np.testing.assert_allclose(wave_header["aexp"], cdm_header["aexp"], rtol=1e-11)
    if (wave_header["levelmin"], wave_header["nlevelmax"], cdm_header["levelmin"]) != (9, 9, 8):
        raise ValueError("Expected the L9 wave and L8-based CDM zoom outputs")
    n = 2**LEVEL
    wave_gas, wave_dark, wave_meta = extract(wave, [.5, .5, .5], LEVEL, n, fdm=True)
    cdm_gas, cdm_dark, cdm_meta = extract(cdm, [.5, .5, .5], LEVEL, n)
    for meta in (wave_meta, cdm_meta):
        if any(meta["mass_msun"][family] != 0. for family in ("stars", "black_holes")):
            raise ValueError("Pre-collapse comparison requires gas-only baryons")
    for fdm_mass, cdm_mass in ((wave_gas.sum(), cdm_gas.sum()), (wave_dark.sum(), cdm_dark.sum())):
        np.testing.assert_allclose(fdm_mass, cdm_mass, rtol=1e-6)
    for gas, dark in ((wave_gas, wave_dark), (cdm_gas, cdm_dark)):
        np.testing.assert_allclose(gas.sum() / (gas.sum() + dark.sum()),
                                   wave_header["omega_b"] / wave_header["omega_m"], rtol=1e-6)

    masses = (wave_gas, wave_dark, cdm_gas, cdm_dark)
    fine = force_comparison(*masses, wave_header)
    restricted = (mass.reshape(n//2, 2, n//2, 2, n//2, 2).sum(axis=(1, 3, 5)) for mass in masses)
    coarse = force_comparison(*restricted, wave_header)
    np.testing.assert_allclose(hjm["a"], wave_header["aexp"], rtol=1e-11)
    if (hjm["native_mesh"], hjm["comparison_mesh"]) != (512, n):
        raise ValueError("HJM control meshes do not match the recorded wave comparison")
    return dict(redshift=1. / wave_header["aexp"] - 1., wave_header=wave_header, cdm_header=cdm_header,
                wave=wave_meta, cdm=cdm_meta, meshes=[fine, coarse],
                hjm_wave_relative_rms_common_mesh=hjm["common_L8"]["total_force_relative_error"],
                assignment="Conservative gas and wave leaf volumes, cell-centred CIC for CDM. "
                           "The coarse reconstruction sums eight adjacent mass cells.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("wave", "cdm", "hjm"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.wave, args.cdm, json.loads(args.hjm.read_text())),
                     indent=2, allow_nan=False))
