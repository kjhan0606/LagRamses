"""Measure density gauge differences for the exact G451 z=99 transfer inputs."""

import argparse
import json
from pathlib import Path
import re

import numpy as np
from scipy.interpolate import CubicSpline

from qumond_camb_thermo_probe import H, TRANSFER_NAMES, lattice_shells, lcdm_hubble99, solve

C_KM_S = 299792.458
BOX_MPC_H = 25.
NS = .965
Z = 99.
BANDS = np.array([0., .5, 2., 8., 16., 32., 64., 256., 2048.])
EXTENDED = (*TRANSFER_NAMES, "v_newtonian_cdm", "v_baryon_cdm")


def gauge_shift(k_h, c_cdm, velocity_scale):
    # CAMB stores C_c = -k*sigma/H_conformal. The time shift gives
    # Delta_N - Delta_S = -3 H_conformal*sigma/k for baryon rest mass.
    return 3 * (velocity_scale / (C_KM_S * k_h)) ** 2 * c_cdm


def spline(k, values):
    if not np.all(np.isfinite(values)) or not (0 < k[0] and np.all(np.diff(k) > 0)):
        raise ValueError("Invalid CAMB transfer table")
    fixed_sign = np.all(values > 0) or np.all(values < 0)
    ordinate = np.log(np.abs(values)) if fixed_sign else values
    fit = CubicSpline(np.log(k), ordinate, bc_type="natural", extrapolate=False)

    def evaluate(wave):
        result = fit(np.log(wave))
        return np.sign(values[0]) * np.exp(result) if fixed_sign else result

    return evaluate


def accumulate(k, weights, density, convergence, correction):
    bands = np.searchsorted(BANDS, k, side="right") - 1
    moments = (density**2, correction**2, correction * (2 * density + correction),
               convergence**2, density * convergence, correction * convergence)
    return np.array([np.bincount(bands, weights=weights * row, minlength=len(BANDS)-1) for row in moments])


def statistics(moment):
    density, shift, variance_change, velocity, covariance, covariance_change = moment
    scale = np.sqrt(density * velocity)
    return dict(correction_rms_over_synchronous_rms=float(np.sqrt(shift / density)),
                fractional_density_variance_change=float(variance_change / density),
                synchronous_density_convergence_correlation=float(covariance / scale),
                covariance_change_over_synchronous_rms_product=float(covariance_change / scale))


def lattice_measurement(k, counts, tables, n):
    result = {}
    for model, table in tables.items():
        if not table[0][0] <= k[0] <= k[-1] <= table[0][-1]:
            raise ValueError("The CAMB table does not cover the audited Fourier lattice")
        density, convergence, c_cdm = [spline(table[0], values) for values in table[1:4]]
        velocity_scale = table[-1]
        totals = np.zeros((6, len(BANDS)-1))
        mode_counts = np.zeros(len(BANDS)-1, dtype=np.int64)
        for first in range(0, len(k), 500_000):
            rows = slice(first, first + 500_000)
            wave, multiplicity = k[rows], counts[rows]
            totals += accumulate(wave, multiplicity * wave**NS, density(wave), convergence(wave),
                                 gauge_shift(wave, c_cdm(wave), velocity_scale))
            band = np.searchsorted(BANDS, wave, side="right") - 1
            np.add.at(mode_counts, band, multiplicity)
        result[model] = dict(mesh=n, modes=int(mode_counts.sum()),
                             k_h_Mpc=[float(k[0]), float(k[-1])], total=statistics(totals.sum(axis=1)),
                             bands=[dict(k_h_Mpc=[float(BANDS[i]), float(BANDS[i+1])], modes=int(modes),
                                         **statistics(totals[:, i]))
                                    for i, modes in enumerate(mode_counts) if modes])
    return result


def replay(base):
    origin = base / "analysis/qumond_z99_l13_1767533/fine_tighter"
    solve("zoom99_l13", "fine_tighter", Path("gr_replay"), transfer_names=EXTENDED)
    with np.load(origin / "samples.npz", allow_pickle=False) as archived:
        with np.load("gr_replay/samples.npz", allow_pickle=False) as measured:
            np.testing.assert_array_equal(measured["q_Mpc_inv"], archived["q_Mpc_inv"])
            np.testing.assert_array_equal(measured["transfer"][:, :2], archived["transfer"])
    old = json.loads((origin / "settings.json").read_text())
    updated = json.loads(Path("gr_replay/settings.json").read_text())
    if old != dict(updated, transfer_fields=list(TRANSFER_NAMES)) or updated["transfer_fields"] != list(EXTENDED):
        raise ValueError("CAMB replay does not match the original setup")


def audit(base):
    ic = base / "initial_conditions"
    paired = ic / "g451_l13_ic_pair_1912083"
    lcdm = np.loadtxt(ic / "lcdm_peak_l13_ic_1772684/transfer_z99.dat")
    qumond = np.loadtxt(ic / "qumond_peak_l13_ic_1768731/transfer_z99.dat")
    if lcdm.shape[1] != 13 or qumond.shape[1] != 13:
        raise ValueError("Expected CAMB/MUSIC transfer tables with 13 columns")
    with np.load("gr_replay/samples.npz", allow_pickle=False) as raw:
        np.testing.assert_allclose(qumond[:, 0], raw["q_Mpc_inv"] / H, rtol=4*np.finfo(float).eps, atol=0)
        np.testing.assert_array_equal(qumond[:, [2, 11]], raw["transfer"][:, :2])
        q_cdm, q_relative = raw["transfer"][:, 2:].astype(float).T
    q_hubble = json.loads(Path("gr_replay/settings.json").read_text())["H_km_s_Mpc"]
    hubble = {"l": lcdm_hubble99(), "q": q_hubble}
    tables, normalization = {}, {}
    for model, table, c_cdm, relative in (("l", lcdm, lcdm[:, 10], lcdm[:, 12]),
                                          ("q", qumond, q_cdm, q_relative)):
        k, density, convergence = table[:, [0, 2, 11]].T
        velocity_scale = hubble[model] / (H * (1 + Z))
        use = (k >= 2 * np.pi / BOX_MPC_H) & (k <= 32.)
        residual = convergence[use] - c_cdm[use] + C_KM_S * k[use] * relative[use] / velocity_scale
        identity_error = np.linalg.norm(residual) / np.linalg.norm(c_cdm[use])
        if not identity_error < 2.e-6:
            raise ValueError(f"CAMB velocity convention failed the relative-velocity identity for {model}")
        tables[model] = (k, density, convergence, c_cdm, velocity_scale)
        log = (paired / model / "music.conf_log.txt").read_text()
        values = {name: float(re.search(rf"cosmology/{name}\s*=\s*(\S+)", log)[1])
                  for name in ("pnorm", "vfact")}
        normalization[model] = dict(values, gr_velocity_scale=velocity_scale,
                                    music_over_gr_velocity_scale=values["vfact"] / velocity_scale,
                                    velocity_identity_relative_l2=float(identity_error))
    output = dict(redshift=Z, box_Mpc_h=BOX_MPC_H, normalization=normalization, lattices={},
                  scope="Expected spectra on periodic Fourier lattices before nested-grid assignment and filtering.")
    for n in (256, 8192):
        k, count = lattice_shells(n, BOX_MPC_H / n)
        output["lattices"][str(n)] = lattice_measurement(k, count, tables, n)
        del k, count
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("replay", "audit"))
    parser.add_argument("base", type=Path)
    args = parser.parse_args()
    {"replay": replay, "audit": audit}[args.stage](args.base)
